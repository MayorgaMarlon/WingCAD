"""Separate chord and span refinement with the same native pressure method."""
from pathlib import Path
import hashlib
import json
import sys
import tomllib
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk, B, C, Q, L, D
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.regional_force_control import fractions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--method', choices=('native', 'least_squares'), default='native')
    args = parser.parse_args()
    connected = args.method == 'least_squares'
    base = ROOT/'exports/flowpanel/weber'
    dest = Path(__file__).parent/'results'/('ls_directional_control' if connected else 'native_directional_control')
    dest.mkdir(parents=True, exist_ok=True)
    folders = {name:base/('uniform_span_cross' if connected else 'native_directional_control')/name/'results'
               for name in ('c24_s24', 'c54_s24', 'c36_s16', 'c36_s36')}
    folders['c36_s24'] = base/('uniform_span_arc' if connected else 'cad_official_method')/'medium/results'
    x, eta = np.meshgrid(np.linspace(.01, .99, 121), np.linspace(.05, .95, 25))
    configs, samples, provenance, regional = {}, {}, [], {}
    for name, folder in folders.items():
        cfg = tomllib.loads((folder/'coefficients.toml').read_text())
        configs[name] = cfg
        assert cfg['pressure_reconstruction'] == ('least_squares' if connected else 'legacy_flowpanel')
        assert cfg['spacing'] == 'bounded' and cfg['span_spacing'] == 'uniform'
        assert cfg['contour_metric'] == 'arc' and cfg['connected_root'] == connected
        assert not cfg['closed_tips'] and not cfg['reference_nodes_used']
        nc, ns = (int(v[1:]) for v in name.split('_'))
        assert cfg['contour_intervals'] == 2*nc and cfg['span_intervals'] == ns
        assert cfg['panels'] == 8*nc*ns and cfg['wake_segments'] == 2*ns
        assert cfg['maximum_sampled_node_CAD_distance_mm'] < .001
        assert cfg['normal_velocity_residual_mps']/cfg['speed_mps'] < 1e-8
        filenames = ('wing_C.vtk',) if connected else ('wing_L.vtk','wing_R.vtk')
        all_forces = sum(read_vtk(folder/filename)[2].sum(axis=0) for filename in filenames)
        np.testing.assert_allclose([all_forces@L/(Q*B*C), all_forces@D/(Q*B*C)],
                                   [cfg['CL'],cfg['CD_inviscid']], atol=1e-10)
        partition = np.zeros((3,3,3))
        for filename in filenames:
            triangles, _, forces = read_vtk(folder/filename)
            coordinates = np.stack(((triangles[:,:,0]-abs(triangles[:,:,1]))/C,
                                    2*abs(triangles[:,:,1])/B),axis=-1)
            for triangle, force in zip(coordinates, forces):
                partition += fractions(triangle, [-1e-9,.05,.95,1+1e-9])[:,:,None]*force
        np.testing.assert_allclose(partition.sum(axis=(0,1)), all_forces, atol=1e-8, rtol=1e-9)
        regional[name] = dict(CL=partition@L/(Q*B*C), CD=partition@D/(Q*B*C))
        path = folder/('wing_C.vtk' if connected else 'wing_R.vtk')
        nodes, cells, fields = load_fields(path)
        tri = nodes[cells]; centers = tri.mean(axis=1)
        samples[name] = {}
        for field, value in [('Cp', fields['Cp']), ('principal', fields['U']-fields['Ugradmu']),
                             ('gradient', fields['Ugradmu'])]:
            sides = []
            for upper in (True,False):
                mask = ((centers[:,2]>=0)==upper) & (centers[:,1]>0)
                sides.append(sample_panels(tri[mask], value[mask], x, eta) if value.ndim == 1
                             else np.stack([sample_panels(tri[mask],value[mask,i],x,eta) for i in range(3)],axis=-1))
            samples[name][field] = np.array(sides)
            assert np.isfinite(samples[name][field]).all()
        for filename in (*filenames,'coefficients.toml'):
            path=folder/filename
            provenance.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    for key in ('source_sha256','speed_mps','aoa_deg','density_kg_m3','bref_m','sref_m2','triangulation','flowpanel_version'):
        assert len({c[key] for c in configs.values()})==1, key
    rows=[]
    directions={'chord':('c24_s24','c36_s24','c54_s24'), 'span':('c36_s16','c36_s24','c36_s36')}
    for direction, names in directions.items():
        for old,new in zip(names,names[1:]):
            a,b=samples[old],samples[new];ca,cb=configs[old],configs[new]
            delta=b['Cp']-a['Cp'];u0=a['principal']+a['gradient'];u1=b['principal']+b['gradient']
            pieces={k:-np.sum((u0+u1)*(b[k]-a[k]),axis=-1)/ca['speed_mps']**2 for k in ('principal','gradient')}
            raw=(np.sum(u0*u0,axis=-1)-np.sum(u1*u1,axis=-1))/ca['speed_mps']**2
            np.testing.assert_allclose(sum(pieces.values()),raw,atol=1e-12,rtol=0)
            cl=100*abs(cb['CL']/ca['CL']-1);cd=100*abs(cb['CD_inviscid']/ca['CD_inviscid']-1)
            rms=float(np.sqrt(np.mean(delta**2)));p95=float(np.quantile(abs(delta),.95))
            rows.append(dict(direction=direction,pair=f'{old} -> {new}',CL_percent=cl,CD_percent=cd,
                Cp_RMS=rms,Cp_p95=p95,principal_contribution_RMS=float(np.sqrt(np.mean(pieces['principal']**2))),
                gradient_contribution_RMS=float(np.sqrt(np.mean(pieces['gradient']**2))),
                regional_delta_CL=(regional[new]['CL']-regional[old]['CL']).tolist(),
                regional_delta_CD=(regional[new]['CD']-regional[old]['CD']).tolist(),
                passed=bool(cl<=1 and cd<=5 and rms<=.02 and p95<=.05)))
    summary=dict(cases=configs,pairs=rows,inputs=provenance,
        regional_axes=['chord: leading 0-.05, middle .05-.95, trailing .95-1',
                       'absolute span: root 0-.05, interior .05-.95, tip .95-1'],
        note='One directional sequence alone cannot establish full mesh convergence. Contributions describe raw Bernoulli Cp; their RMS values are not additive. Reported Cp metrics use saved Cp including TE correction. No smoothing or clipping.')
    (dest/'audit.json').write_text(json.dumps(summary,indent=2))
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for direction,names in directions.items():
        for ax,key in zip(axes,('CL','CD_inviscid')):
            ax.plot([configs[n]['panels'] for n in names],[configs[n][key] for n in names],'o-',label=direction+' refinement')
            ax.set(xlabel='Panels',ylabel=key);ax.grid(alpha=.25);ax.legend()
    fig.tight_layout();fig.savefig(dest/'coefficients.png',dpi=160);plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True,sharey=True)
    for col,(direction,names) in enumerate(directions.items()):
        delta=samples[names[-1]]['Cp']-samples[names[-2]]['Cp']
        for side in range(2):
            ax=axes[side,col]
            plot=ax.pcolormesh(x,eta,delta[side],shading='nearest',cmap='coolwarm',vmin=-.1,vmax=.1)
            ax.set(title=f'{direction}: '+('upper' if side==0 else 'lower'),xlabel='x/c',ylabel='2y/b')
            fig.colorbar(plot,ax=ax,label='Cp fine minus medium')
    fig.tight_layout();fig.savefig(dest/'pressure_changes.png',dpi=160);plt.close(fig)
    keys=('direction','pair','CL_percent','CD_percent','Cp_RMS','Cp_p95','passed')
    table='<table><tr>'+''.join(f'<th>{k}</th>' for k in keys)+'</tr>'+''.join('<tr>'+''.join(
        f'<td>{r[k]:.6g}</td>' if isinstance(r[k],float) else f'<td>{r[k]}</td>' for k in keys)+'</tr>' for r in rows)+'</table>'
    region_table='<h2>Signed CD changes by region (last refinement)</h2><table><tr><th>Direction</th><th>Chord region</th><th>Root</th><th>Interior span</th><th>Tip</th></tr>'
    for row in rows[1::2]:
        for label, values in zip(('Leading edge','Middle chord','Trailing edge'),row['regional_delta_CD']):
            region_table += '<tr><td>'+row['direction']+'</td><td>'+label+'</td>'+''.join(f'<td>{v:+.7f}</td>' for v in values)+'</tr>'
    region_table += '</table><p>Exact polygon-area partition of constant panel forces. Edge regions: first/last 5% of chord and half-span. Signed changes may cancel; these are not errors against an exact solution.</p>'
    (dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Directional refinement</title>'
        '<style>body{font:17px system-ui;max-width:1200px;margin:35px auto}td,th{padding:10px;border-bottom:1px solid #ccc}img{max-width:100%}</style>'
        '<h1>Independent WingCAD: directional refinement</h1><p>Same CAD, '+('least-squares pressure, connected root' if connected else 'native pressure, separately indexed half-wings')+', open tips, 30 m/s, 4.2 degrees.</p>'
        '<p>Fixed raw panel sampling: x/c 0.01–0.99, eta 0.05–0.95, both surfaces. Limits: CL 1%, CD 5%, Cp RMS 0.02, p95 0.05.</p>'
        +table+'<img src="coefficients.png"><img src="pressure_changes.png"><p>Heatmap color range is limited to +/-0.1 for display only; all metrics use unclipped values.</p>'+region_table+'<p>'+summary['note']+'</p>',encoding='utf-8')
    print(json.dumps(rows,indent=2))


if __name__=='__main__':main()
