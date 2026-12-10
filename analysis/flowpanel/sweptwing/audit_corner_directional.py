"""Directional fixed-solution replay with the validated corner test operator."""
from pathlib import Path
import csv,json,hashlib,sys,tomllib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.validate_corner_stencil import corner_gradient
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare import B,C,Q,L,D
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=False)
    base=ROOT/'exports/flowpanel/weber'
    folders={n:base/'native_directional_control'/n/'results' for n in ('c24_s24','c54_s24','c36_s16','c36_s36')}
    folders['c36_s24']=base/'cad_official_method/medium/results'
    criteria=json.loads((base/'cad_official_method/criteria.json').read_text())
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    samples={};results={};configs={};hashes={};stencils=[]
    for name,folder in folders.items():
        def record(p):
            hashes[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();return p
        cfg=tomllib.loads(record(folder/'coefficients.toml').read_text());configs[name]=cfg
        assert cfg['pressure_reconstruction']=='legacy_flowpanel' and not cfg['connected_root']
        assert (cfg['speed_mps'],cfg['aoa_deg'],cfg['density_kg_m3'])==(30.,4.2,1.225)
        assert cfg['normal_velocity_residual_mps']/30<1e-8
        blocks=[];groups=[];no=co=0
        for side,sign in (('L',1),('R',-1)):
            nodes,cells,f=load_fields(record(folder/f'wing_{side}.vtk'))
            edges={}
            for i,cell in enumerate(cells):
                for a,b in zip(cell,np.roll(cell,-1)):
                    if np.max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-C))<1e-9:
                        edges.setdefault(tuple(sorted((a,b))),[]).append(i)
            for pair in edges.values():
                assert len(pair)==2
                upper,lower=sorted(pair,key=lambda i:-nodes[cells[i],2].mean())
                groups.append(np.array([upper,upper+1,lower,lower-1])+co)
            blocks.append((nodes,(cells if sign==1 else cells[:,[0,2,1]])+no,sign*f['Gamma'],f))
            no+=len(nodes);co+=len(cells)
        nodes=np.concatenate([b[0] for b in blocks]);cells=np.concatenate([b[1] for b in blocks]);groups=np.array(groups)
        gamma=np.concatenate([b[2] for b in blocks]);grad=np.concatenate([b[3]['Ugradmu'] for b in blocks])
        principal=np.concatenate([b[3]['U']-b[3]['Ugradmu'] for b in blocks])
        cp_saved=np.concatenate([b[3]['Cp'] for b in blocks]);f_saved=np.concatenate([b[3]['F'] for b in blocks])
        def pressure(g):
            cp=1-np.sum((principal+g)**2,axis=1)/900
            for group in groups:cp[group]=cp[group].mean()
            return cp
        np.testing.assert_allclose(pressure(grad),cp_saved,atol=1e-8,rtol=0)
        tri=nodes[cells];centers=tri.mean(axis=1);av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
        np.testing.assert_allclose(-Q*cp_saved[:,None]*av,f_saved,atol=1e-8,rtol=0)
        np.testing.assert_allclose([f_saved.sum(axis=0)@L/(Q*B*C),f_saved.sum(axis=0)@D/(Q*B*C)],
            [cfg['CL'],cfg['CD_inviscid']],atol=1e-10,rtol=0)
        corrected,audits,selected=corner_gradient(nodes,cells,gamma,grad,groups,'cad',name);stencils.extend(audits)
        cp=pressure(corrected);force=-Q*cp[:,None]*av
        ids=[]
        for upper in (True,False):
            mask=(centers[:,1]>0)&((centers[:,2]>0)==upper)
            index=sample_panels(tri[mask],np.flatnonzero(mask),x,eta)
            assert np.isfinite(index).all();ids.append(index.astype(int))
        ids=np.array(ids)
        samples[name]=dict(principal=principal[ids],gradient=corrected[ids],Cp=cp[ids])
        np.testing.assert_allclose(cp[ids],cp_saved[ids],atol=1e-12,rtol=0)
        # Save exact sampled cell identities, vectors and pressures for reproducibility.
        np.savez_compressed(out/f'{name}_samples.npz',x=x,eta=eta,cell_ids=ids,**samples[name])
        results[name]=dict(case=name,panels=len(cells),CL=float(force.sum(axis=0)@L/(Q*B*C)),
            CD=float(force.sum(axis=0)@D/(Q*B*C)),Cp_min=float(cp.min()))
        print(name,'checked',flush=True)
    for key in ('source_sha256','speed_mps','aoa_deg','density_kg_m3','sref_m2','bref_m','triangulation',
                'flowpanel_version','spacing','span_spacing','contour_metric','closed_tips','reference_nodes_used'):
        assert len({c[key] for c in configs.values()})==1,key
    pairs=[];regions=[];maps={}
    directions={'chord':('c24_s24','c36_s24','c54_s24'),'span':('c36_s16','c36_s24','c36_s36')}
    rms=lambda a:float(np.sqrt(np.mean(a*a)))
    for direction,names in directions.items():
        for old,new in zip(names,names[1:]):
            a,b=samples[old],samples[new];u0=a['principal']+a['gradient'];u1=b['principal']+b['gradient']
            delta=b['Cp']-a['Cp']
            pieces={k:-np.sum((u0+u1)*(b[k]-a[k]),axis=-1)/900 for k in ('principal','gradient')}
            raw=(np.sum(u0*u0,axis=-1)-np.sum(u1*u1,axis=-1))/900
            np.testing.assert_allclose(pieces['principal']+pieces['gradient'],raw,atol=1e-12,rtol=0)
            metrics=dict(CL_relative_percent=100*abs(results[new]['CL']/results[old]['CL']-1),
                CD_relative_percent=100*abs(results[new]['CD']/results[old]['CD']-1),Cp_rms=rms(delta),Cp_p95=float(np.quantile(abs(delta),.95)))
            row=dict(direction=direction,old=old,new=new,**metrics,
                CL_signed_percent=100*(results[new]['CL']/results[old]['CL']-1),CD_signed_percent=100*(results[new]['CD']/results[old]['CD']-1),
                principal_delta_speed_RMS=float(np.sqrt(np.mean(np.sum((b['principal']-a['principal'])**2,axis=-1)))),
                gradient_delta_speed_RMS=float(np.sqrt(np.mean(np.sum((b['gradient']-a['gradient'])**2,axis=-1)))),
                principal_Cp_contribution_RMS=rms(pieces['principal']),gradient_Cp_contribution_RMS=rms(pieces['gradient']),
                raw_Cp_delta_RMS=rms(raw),passed=all(metrics[k]<=criteria[k] for k in metrics))
            pairs.append(row)
            for label,mask in [('leading',x<.05),('middle',(x>=.05)&(x<=.95)),('trailing',x>.95)]:
                regions.append(dict(direction=direction,old=old,new=new,region=label,Cp_RMS=rms(delta[:,mask]),
                    principal_Cp_RMS=rms(pieces['principal'][:,mask]),gradient_Cp_RMS=rms(pieces['gradient'][:,mask])))
            maps[direction]=delta
    for name,rows in [('coefficients.csv',list(results.values())),('refinement.csv',pairs),('regions.csv',regions)]:
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    manifest=dict(inputs_sha256=hashes,criteria=criteria,cases=results,pairs=pairs,regions=regions,stencils=stencils,
        note='Saved solves, new corner-only postprocessing. Samples have identical projected x/c and eta, not necessarily identical 3D height. Decomposition is of raw Bernoulli pressure; RMS contributions are not additive. No clipping or smoothing. No production changes.')
    (out/'audit.json').write_text(json.dumps(manifest,indent=2))
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True,sharey=True)
    limit=max(float(np.max(abs(d))) for d in maps.values())
    for col,(direction,delta) in enumerate(maps.items()):
        for side in range(2):
            ax=axes[side,col];im=ax.pcolormesh(x,eta,delta[side],cmap='coolwarm',vmin=-limit,vmax=limit,shading='nearest')
            ax.set(title=f'{direction}, '+('upper' if side==0 else 'lower'),xlabel='x/c',ylabel='2y/b')
            fig.colorbar(im,ax=ax,label='Delta Cp')
    fig.tight_layout();fig.savefig(out/'pressure_changes.png',dpi=160);plt.close(fig)
    table=''.join(f"<tr><td>{p['direction']} {p['old']} → {p['new']}</td><td>{p['CL_signed_percent']:+.3f}</td><td>{p['CD_signed_percent']:+.3f}</td><td>{p['Cp_rms']:.5f}</td><td>{p['Cp_p95']:.5f}</td><td>{p['passed']}</td></tr>" for p in pairs)
    (out/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Corner-corrected directional control</title>
    <style>body{font:18px system-ui;max-width:1200px;margin:40px auto}td,th{padding:10px;border-bottom:1px solid #ccc}img{max-width:100%}</style>
    <h1>Refinamiento direccional con corrección de esquinas fija</h1>
    <p>Cinco soluciones guardadas, misma geometría CAD, 30 m/s, 4,2°, 1,225 kg/m³. Se reconstruyen únicamente cuatro triángulos de esquina por malla.
    No se ejecutan nuevas soluciones aerodinámicas. Comparación de 6.050 muestras en posiciones proyectadas idénticas.</p>
    <table><tr><th>Par</th><th>ΔCL %</th><th>ΔCD %</th><th>RMS ΔCp</th><th>p95</th><th>Cumple</th></tr>'''+table+'''
    </table><img src="pressure_changes.png" alt="Cambios de presión por refinamiento direccional">
    <p>Los cambios de signo opuesto pueden compensarse cuando se refinan ambas direcciones simultáneamente.
    La descomposición de velocidad no identifica por sí sola un error del gradiente: ambas contribuciones están acopladas y sus RMS no se suman.
    Los puntos coinciden en x/c y 2y/b, pero no necesariamente en altura física. No hay recorte ni suavizado de datos.</p>
    <a href="refinement.csv">Velocidades, presión y criterios</a> · <a href="regions.csv">Descomposición regional</a> · <a href="audit.json">Procedencia y comprobaciones</a>''',encoding='utf-8')
    print(json.dumps(pairs,indent=2))

if __name__=='__main__':main()
