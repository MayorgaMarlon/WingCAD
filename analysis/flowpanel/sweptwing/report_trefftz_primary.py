"""Common Trefftz metric for saved official and independent CAD solutions."""
from pathlib import Path
import sys,json,tomllib,hashlib
import numpy as np
from wake_forces import trefftz,from_solution
from reconstruct_pressure import load_fields
ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'exports/flowpanel/weber'

def metrics(name,cfg,nodes,cells,gamma,cl,cd):
    wake=from_solution(nodes,cells,{'Gamma':gamma},cfg)
    assert wake['CL_wake']*cl>0 and .5<abs(wake['CL_wake']/cl)<1.5, 'Wake lift/sign inconsistency'
    ar=cfg['bref_m']**2/cfg['sref_m2']
    limit=wake['CL_wake']**2/(np.pi*ar)
    return dict(case=name,triangles=len(cells),primary_drag='CD_trefftz',CL_pressure=cl,CD_pressure=cd,
                **wake,AR=ar,elliptic_reference_same_wake_CL=limit,e_wake=limit/wake['CD_trefftz'],
                e_pressure_CL=cl**2/(np.pi*ar*wake['CD_trefftz']),
                e_consistency_pass=bool(0<limit/wake['CD_trefftz']<=1),
                wake_direction=[float(np.cos(np.deg2rad(cfg['aoa_deg']))),0.,float(np.sin(np.deg2rad(cfg['aoa_deg'])))])

def main():
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False);rows=[]
    for level in ('coarse','medium','fine'):
        folder=BASE/'official_refinement'/level
        cfg=tomllib.loads((folder/'coefficients.toml').read_text())
        cfg.update(bref_m=2.4892,sref_m2=2.4892*.49784,wake_segments=2*cfg['span_intervals'])
        halves=[load_fields(folder/f'wing_{s}.vtk') for s in ('L','R')]
        # Official right body uses inward normals/negative CPoffset. Ring
        # strength changes sign with reversed winding; normalize geometrically,
        # never by matching a target CL or taking absolute circulation.
        orientations=[]
        for nodes_h,cells_h,fields_h in halves:
            expected=cfg['speed_mps']*np.array([np.cos(np.deg2rad(cfg['aoa_deg'])),0.,np.sin(np.deg2rad(cfg['aoa_deg']))])
            np.testing.assert_allclose(fields_h['Uinf'],np.broadcast_to(expected,fields_h['Uinf'].shape),atol=1e-10,rtol=0)
            tri=nodes_h[cells_h]
            normals=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
            orient=int(np.sign(np.median(normals[:,2]*tri.mean(axis=1)[:,2])))
            assert orient in (-1,1)
            orientations.append(orient)
            if orient<0:
                cells_h[:]=cells_h[:,[0,2,1]]
                fields_h['Gamma']*=-1
        allnodes=np.vstack([h[0] for h in halves]);cells=np.vstack((halves[0][1],halves[1][1]+len(halves[0][0])))
        # Weld coincident half-wing root nodes for a continuous wake chain.
        _,index,inverse=np.unique(np.round(allnodes,11),axis=0,return_index=True,return_inverse=True)
        nodes=allnodes[index];cells=inverse[cells]
        gamma=np.concatenate([h[2]['Gamma'] for h in halves])
        rows.append(metrics('tutorial_'+level,cfg,nodes,cells,gamma,cfg['CL'],cfg['CD_inviscid']))
        rows[-1]['original_half_normal_signs']=orientations
    for study,names in [('parent_cross_20261101',('c122_s36','c122_s54','c122_s81','c183_s81')),
                        ('tip_cosine_solved_20261110',('c122_s36','c122_s54','c122_s81'))]:
        for name in names:
            folder=BASE/study/name
            if not (folder/'audit.toml').exists():continue
            audit=tomllib.loads((folder/'audit.toml').read_text());assert audit['complete']
            source=Path(audit['source'])
            for f,h in audit['source_hashes'].items():assert hashlib.sha256((source/f).read_bytes()).hexdigest()==h
            cfg=tomllib.loads((source/'case.toml').read_text());cfg['wake_segments']=2*cfg['span_intervals']
            nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
            gamma=np.repeat(np.loadtxt(folder/'gamma.csv',delimiter=','),2)
            cl,cd=audit['CL'],audit['CD'];pressure_method='linear'
            rec=BASE/('parent_cross_final_20261101' if study=='parent_cross_20261101' else 'tip_cosine_quadratic_20261110')/name/'audit.json'
            if rec.exists():
                r=next(r for r in json.loads(rec.read_text())['records'] if r['method']=='quadratic_candidate')
                cl,cd=r['CL'],r['CD'];pressure_method='quadratic'
            row=metrics(study+'/'+name,cfg,nodes,cells,gamma,cl,cd)
            cpdir=rec.parent if rec.exists() else folder
            cp=np.loadtxt(cpdir/('quadratic_candidate_cp.csv' if rec.exists() else 'cp.csv'),delimiter=',')
            raw=np.loadtxt(cpdir/('quadratic_candidate_cp_raw.csv' if rec.exists() else 'cp_raw.csv'),delimiter=',')
            owners={};nc=cfg['contour_intervals']
            for i,cell in enumerate(cells):
                for a,b in zip(cell,np.roll(cell,-1)):
                    if a%nc==0 and b%nc==0:owners.setdefault(tuple(sorted((int(a),int(b)))),[]).append(i//2)
            corrected=raw.copy()
            assert len(owners)==cfg['wake_segments']
            for pair in owners.values():
                assert len(pair)==2
                a,b=pair;corrected[a]=corrected[b]=(raw[a]+raw[b])/2
            np.testing.assert_allclose(corrected,cp,atol=1e-12,rtol=0)
            tri=nodes[cells];av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
            d=np.array(row['wake_direction'])
            te_delta=float((-np.repeat(cp-raw,2)[:,None]*av).sum(axis=0)@d/cfg['sref_m2'])
            row.update(TE_pressure_pairing_verified=True,TE_pressure_correction_delta_CD=te_delta,
                       TE_pressure_affects_wake=False,normal_residual_mps=audit['normal_residual'])
            row.update(pressure_method=pressure_method,smallest_span_interval_mm=cfg['smallest_span_interval_mm'])
            rows.append(row)
    pairs=[]
    for a,b in zip(rows,rows[1:]):
        if a['case'].split('/')[0]==b['case'].split('/')[0] or a['case'].startswith('tutorial') and b['case'].startswith('tutorial'):
            pairs.append(dict(old=a['case'],new=b['case'],CD_change_percent=100*abs(b['CD_trefftz']/a['CD_trefftz']-1),CL_wake_change_percent=100*abs(b['CL_wake']/a['CL_wake']-1)))
    data=dict(cases=rows,pairs=pairs,scope='Trefftz primary for this study; raw pressure retained. Wake CL used for self-consistent efficiency. No empirical lift rescaling. e<=1 is a classical planar-wing consistency check, not proof of convergence for a nonplanar projected rigid wake.',pending_cosine_cases=3-sum(r['case'].startswith('tip_cosine') for r in rows))
    data['criteria']=dict(CD_change_percent=1.,CL_wake_change_percent=1.,required_successive_pairs=2,
                          note='Study criterion declared for reporting; does not certify regional pressure or remove estimator quadrature error.')
    for pair in pairs:
        pair['global_wake_pass']=pair['CD_change_percent']<=1 and pair['CL_wake_change_percent']<=1
    (out/'audit.json').write_text(json.dumps(data,indent=2))
    table=''.join(f"<tr><td>{r['case']}</td><td>{r['CD_trefftz']:.8f}</td><td>{r['CL_wake']:.6f}</td><td>{r['e_wake']:.5f}</td><td>{r['CD_pressure']:.8f}</td></tr>" for r in rows)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(12,4),constrained_layout=True)
    for prefix,label in [('tutorial','Tutorial refined'),('parent_cross','WingCAD uniform'),('tip_cosine','WingCAD cosine')]:
        group=[r for r in rows if r['case'].startswith(prefix)]
        if not group:continue
        axes[0].plot([r['triangles'] for r in group],[r['CD_trefftz'] for r in group],'o-',label=label)
        axes[1].plot([r['triangles'] for r in group],[r['e_wake'] for r in group],'o-',label=label)
    axes[0].set(ylabel='CD Trefftz');axes[1].set(ylabel='e using CL wake');axes[1].axhline(1,color='gray',ls='--')
    for ax in axes:ax.set_xlabel('Triangles');ax.grid(alpha=.3);ax.legend()
    fig.savefig(out/'trefftz.png',dpi=160);plt.close(fig)
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px sans-serif;margin:35px}td,th{padding:9px;border-bottom:1px solid #ddd}img{max-width:100%}</style><h1>Trefftz como métrica principal</h1><p>'+data['scope']+'</p><p>Son secuencias distintas: el último punto uniforme refina cuerda; la serie coseno mantiene c122. El estimador sigue siendo de orden bajo y estela rígida. No se sustituye el CD guardado de presión del ejecutable ni se declara exactitud física.</p><img src="trefftz.png"><table><tr><th>Caso</th><th>CD Trefftz</th><th>CL estela</th><th>e</th><th>CD presión</th></tr>'+table+'</table><pre>'+json.dumps(pairs,indent=2)+'</pre><p>Casos coseno pendientes: '+str(data['pending_cosine_cases'])+'</p>',encoding='utf-8')
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
