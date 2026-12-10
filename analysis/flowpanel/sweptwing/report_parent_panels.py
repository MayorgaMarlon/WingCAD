"""Assess raw parent-panel Cp against the unchanged fixed-grid criteria."""
from pathlib import Path
import json
import sys
import tomllib
import hashlib
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
from analysis.flowpanel.sweptwing.compare import section_samples, section_plot_segments


def main():
    base = ROOT/'exports/flowpanel/weber/parent_panel_control'
    dest = Path(__file__).parent/'results/parent_panel_control'
    dest.mkdir(parents=True, exist_ok=True)
    sequences = {'chord': ('c24_s24','c36_s24','c54_s24','c81_s24','c122_s24','c183_s24'),
                 'span': ('c36_s16','c36_s24','c36_s36','c36_s54','c36_s81','c36_s122'),
                 'both': ('c24_s16','c36_s24','c54_s36','c81_s54','c122_s81')}
    sequences = {k:tuple(n for n in names if (base/n/'audit.toml').exists()) for k,names in sequences.items()}
    cases, samples, provenance = {}, {}, {}
    x, eta = np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    for name in set(sum(sequences.values(), ())):
        folder=base/name
        cfg=tomllib.loads((folder/'audit.toml').read_text())
        assert cfg['complete']
        source=Path(cfg['source'])
        source_config=tomllib.loads((source/'case.toml').read_text())
        assert source_config['connected_root'] and not source_config['closed_tips']
        assert not source_config['reference_nodes_used']
        assert source_config['speed_mps']==30 and source_config['aoa_deg']==4.2
        assert cfg.get('speed_mps',30)==30 and cfg.get('aoa_deg',4.2)==4.2
        assert source_config['contour_metric']=='arc' and source_config['span_spacing']=='uniform'
        for name_hash,digest in cfg.get('source_hashes',{}).items():
            assert hashlib.sha256((source/name_hash).read_bytes()).hexdigest()==digest
        nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
        cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
        tri=nodes[cells];centers=tri.mean(axis=1)
        av_check=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        assert np.all(np.linalg.norm(av_check,axis=1)>0)
        normals=av_check/np.linalg.norm(av_check,axis=1)[:,None]
        assert np.all(normals[:,2]*centers[:,2]>0)
        np.testing.assert_allclose(normals[::2],normals[1::2],atol=1e-8,rtol=0)
        edges=np.sort(np.concatenate([cells[:,[i,(i+1)%3]] for i in range(3)]),axis=1)
        _,counts=np.unique(edges,axis=0,return_counts=True)
        assert counts.max()==2 and (counts==1).sum()==2*source_config['contour_intervals']
        assert all(len(set(a)&set(b))==2 for a,b in zip(cells[::2],cells[1::2]))
        cp=np.repeat(np.loadtxt(folder/'cp.csv',delimiter=','),2)
        samples[name]=np.array([sample_panels(tri[m],cp[m],x,eta)
            for upper in (True,False)
            for m in [((centers[:,2]>=0)==upper)&(centers[:,1]>0)]])
        assert np.isfinite(samples[name]).all()
        # Independent force integration on triangles, including every panel.
        av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
        coeff=-(av*cp[:,None]).sum(axis=0)/1.239223328
        a=np.deg2rad(4.2);drag=np.array([np.cos(a),0,np.sin(a)])
        lift=np.cross(drag,[0,1,0])
        np.testing.assert_allclose([coeff@lift,coeff@drag],[cfg['CL'],cfg['CD']],atol=1e-11)
        cases[name]=cfg
        for path in (source/'nodes_C.csv',source/'cells_C.csv',source/'case.toml',folder/'cp.csv',folder/'gamma.csv'):
            provenance[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    rows=[]
    for direction,names in sequences.items():
        for old,new in zip(names,names[1:]):
            d=samples[new]-samples[old]
            cl=100*abs(cases[new]['CL']/cases[old]['CL']-1)
            cd=100*abs(cases[new]['CD']/cases[old]['CD']-1)
            rms=float(np.sqrt(np.mean(d*d)));p95=float(np.quantile(abs(d),.95))
            rows.append(dict(direction=direction,old=old,new=new,CL_percent=cl,CD_percent=cd,
                             Cp_RMS=rms,Cp_p95=p95,passed=bool(cl<=1 and cd<=5 and rms<=.02 and p95<=.05)))
    acceptance={direction:len([r for r in rows if r['direction']==direction])>=2 and
                all(r['passed'] for r in [r for r in rows if r['direction']==direction][-2:])
                for direction in sequences}
    (dest/'audit.json').write_text(json.dumps(dict(cases=cases,pairs=rows,inputs=provenance,
                                                 last_two_pairs_pass=acceptance),indent=2))
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for direction,names in sequences.items():
        for ax,key in zip(axes,('CL','CD')):
            ax.plot([cases[n]['unknowns'] for n in names],[cases[n][key] for n in names],'o-',label=direction)
            ax.set(xlabel='Parent panels over the complete wing',ylabel=key);ax.grid(alpha=.3);ax.legend()
    fig.tight_layout();fig.savefig(dest/'coefficients.png',dpi=150);plt.close(fig)
    keys=('direction','old','new','CL_percent','CD_percent','Cp_RMS','Cp_p95','passed')
    with (dest/'mesh_changes.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=keys);writer.writeheader();writer.writerows(rows)
    with (dest/'coefficients.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.writer(stream);writer.writerow(('case','triangles','unknowns','CL','CD','normal_residual_mps'))
        for name,cfg in sorted(cases.items()):
            writer.writerow((name,cfg['triangles'],cfg['unknowns'],cfg['CL'],cfg['CD'],cfg['normal_residual']))
    table='<table><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr>'
    for row in rows:
        table+='<tr>'+''.join('<td>'+(f'{row[k]:.6g}' if isinstance(row[k],float) else str(row[k]))+'</td>' for k in keys)+'</tr>'
    (dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;margin:35px}td,th{padding:10px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>Parent-panel solve: independent CAD meshes</h1><p>One unknown per planar parent, two triangles only for kernel evaluation. No averaging of prior solved strengths. Original criteria: CL 1%, CD 5%, Cp RMS 0.02, Cp p95 0.05, two successive passing pairs. All surface forces retained; no smoothing or clipping. Experimental, not enabled in the application.</p><img src="coefficients.png">'+table+'</table>',encoding='utf-8')
    case_table='<table><tr><th>Case</th><th>Triangles</th><th>Unknowns</th><th>CL</th><th>CD</th><th>Normal residual (m/s)</th></tr>'
    for name,cfg in sorted(cases.items(),key=lambda pair:pair[1]['unknowns']):
        case_table+=f'<tr><td>{name}</td><td>{cfg["triangles"]}</td><td>{cfg["unknowns"]}</td><td>{cfg["CL"]:.8f}</td><td>{cfg["CD"]:.8f}</td><td>{cfg["normal_residual"]:.3g}</td></tr>'
    status='<ul>'+''.join(f'<li>{key}: two last pairs pass = {value}</li>' for key,value in acceptance.items())+'</ul>'
    page=dest/'report.html'
    page.write_text(page.read_text(encoding='utf-8')+'<h2>Acceptance</h2>'+status+'<p>Directional sequences keep the other direction fixed and can have different limits. Passing one sequence alone is not full two-dimensional convergence or agreement with the FLOWPanel tutorial.</p><h2>Complete surface force coefficients</h2>'+case_table+'</table><p><a href="audit.json">Numerical data and input hashes</a></p>',encoding='utf-8')
    shown=sequences['both'][-1]
    source=Path(cases[shown]['source'])
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
    cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    cp=np.repeat(np.loadtxt(base/shown/'cp.csv',delimiter=','),2)
    fig,axes=plt.subplots(2,2,figsize=(11,7))
    records=[]
    for ax,eta_section in zip(axes.flat,(.041,.163,.245,.51)):
        for label,cut in zip(('Upper','Lower'),section_samples(nodes[cells],cp,eta_section)):
            line=section_plot_segments(cut);ax.plot(line[:,0],line[:,1],label=label)
            records.extend((shown,eta_section,label,*row) for row in cut)
        ax.set(title=f'2y/b = {eta_section}',xlabel='x/c',ylabel='Cp')
        ax.invert_yaxis();ax.grid(alpha=.3);ax.legend()
    fig.suptitle(f'WingCAD parent-panel solve: {shown} — constant cell pressure')
    fig.tight_layout();fig.savefig(dest/'pressure_sections.png',dpi=160);plt.close(fig)
    with (dest/'pressure_sections.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.writer(stream);writer.writerow(('case','eta','surface','x_mid','Cp','triangle_id','x_start','x_end'));writer.writerows(records)
    page.write_text(page.read_text(encoding='utf-8')+f'<h2>Pressure sections: {shown}</h2><p>Own solved results only; no reference overlay. Each horizontal segment is the unchanged pressure on a cut cell. <a href="pressure_sections.csv">CSV</a></p><img src="pressure_sections.png">',encoding='utf-8')
    print(json.dumps(rows,indent=2))


if __name__=='__main__':
    main()
