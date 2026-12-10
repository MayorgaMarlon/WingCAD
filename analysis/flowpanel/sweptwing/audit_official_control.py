"""Audit identity and two independent refinement sequences without fitting data."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tomllib

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk, B, C, Q, L, D
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields


def main():
    base=ROOT/'exports/flowpanel/weber'
    output=Path(__file__).parent/'results/official_method_control'
    output.mkdir(parents=True,exist_ok=True)
    identity_path=base/'official_adapter_identity_run2/identity.toml'
    identity=tomllib.loads(identity_path.read_text())
    assert identity['passed']
    criteria=json.loads((base/'cad_official_method/criteria.json').read_text())
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    studies={}; inputs=[]
    for label,study,subfolder in [('WingCAD','cad_official_method','results'),
                                 ('Official','official_refinement','')]:
        cases={}; samples={}
        for level in ('coarse','medium','fine'):
            folder=base/study/level/subfolder
            cfg=tomllib.loads((folder/'coefficients.toml').read_text())
            for path in (folder/'coefficients.toml',folder/'wing_L.vtk',folder/'wing_R.vtk'):
                inputs.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            halves=[read_vtk(folder/f'wing_{side}.vtk') for side in ('L','R')]
            tri,cp,force=(np.concatenate([h[i] for h in halves]) for i in range(3))
            np.testing.assert_allclose([force.sum(axis=0)@L/(Q*B*C),force.sum(axis=0)@D/(Q*B*C)],
                                       [cfg['CL'],cfg['CD_inviscid']],rtol=1e-7)
            centers=tri.mean(axis=1); values=[]
            for sign in (1,-1):
                mask=(centers[:,1]>0)&(centers[:,2]*sign>0)
                values.append(sample_panels(tri[mask],cp[mask],x,eta))
            samples[level]=np.array(values)
            assert np.isfinite(samples[level]).all()
            worst=centers[np.argmin(cp)]
            cfg['Cp_min_x_c']=float((worst[0]-abs(worst[1]))/C)
            cfg['Cp_min_abs_eta']=float(2*abs(worst[1])/B)
            # Inspect the actual index-based four-panel TE correction groups.
            # This audit does not alter the saved velocity, pressure or forces.
            groups=0; max_cp_group_spread=0.; min_raw_cp=1.; max_gradient_speed=0.
            for side in ('L','R'):
                nodes,cells,fields=load_fields(folder/f'wing_{side}.vtk')
                edges={}
                for ci,cell in enumerate(cells):
                    for a,b in zip(cell,np.roll(cell,-1)):
                        if np.max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-C))<1e-9:
                            edges.setdefault(tuple(sorted((a,b))),[]).append(ci)
                assert len(edges)==cfg['span_intervals']
                for pair in edges.values():
                    assert len(pair)==2
                    upper,lower=sorted(pair,key=lambda i:-nodes[cells[i],2].mean())
                    indices=[upper,upper+1,lower,lower-1]
                    assert min(indices)>=0 and max(indices)<len(cells)
                    assert len(set(cells[upper]) & set(cells[upper+1]))==2
                    assert len(set(cells[lower]) & set(cells[lower-1]))==2
                    max_cp_group_spread=max(max_cp_group_spread,float(np.ptp(fields['Cp'][indices])))
                    groups+=1
                min_raw_cp=min(min_raw_cp,float(np.min(1-np.sum(fields['U']**2,axis=1)/cfg['speed_mps']**2)))
                max_gradient_speed=max(max_gradient_speed,float(np.max(np.linalg.norm(fields['Ugradmu'],axis=1))))
            assert max_cp_group_spread<1e-10
            cfg['audited_TE_groups']=groups
            cfg['maximum_TE_corrected_Cp_spread']=max_cp_group_spread
            cfg['minimum_Cp_before_TE_averaging']=min_raw_cp
            cfg['maximum_gradient_velocity_mps']=max_gradient_speed
            cases[level]=cfg
        pairs=[]
        for old,new in (('coarse','medium'),('medium','fine')):
            delta=samples[new]-samples[old]
            metrics=dict(CL_relative_percent=100*abs(cases[new]['CL']/cases[old]['CL']-1),
                         CD_relative_percent=100*abs(cases[new]['CD_inviscid']/cases[old]['CD_inviscid']-1),
                         Cp_rms=float(np.sqrt(np.mean(delta**2))),Cp_p95=float(np.quantile(abs(delta),.95)))
            pairs.append(dict(old=old,new=new,**metrics,passed=all(v<=criteria[k] for k,v in metrics.items())))
        studies[label]=dict(cases=cases,pairs=pairs,passed=all(p['passed'] for p in pairs))
    audit=dict(identity=identity,criteria=criteria,studies=studies,inputs=inputs,
               note='Two separate refinement sequences. No reference fitting. No claim of continuum error or pointwise convergence at edges.')
    (output/'audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    shutil.copyfile(identity_path,output/'identity.toml')
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    rows='';checks=''
    with (output/'coefficients.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['study','level','panels','CL','CD','Cp_min','Cp_min_x_c','Cp_min_abs_eta'])
        for i,(label,study) in enumerate(studies.items()):
            for level,cfg in study['cases'].items():
                values=[cfg[k] for k in ('panels','CL','CD_inviscid','Cp_min','Cp_min_x_c','Cp_min_abs_eta')]
                writer.writerow([label,level]+values)
                rows+=f'<tr><td>{label} {level}</td>'+''.join(f'<td>{v:.7g}</td>' for v in values)+'</tr>'
            for j,key in enumerate(('CL','CD_inviscid')):
                axes[i,j].plot([v['panels'] for v in study['cases'].values()],
                               [v[key] for v in study['cases'].values()],'o-')
                axes[i,j].set(title=f'{label}: {key}',xlabel='Panels',ylabel=key);axes[i,j].grid(alpha=.3)
            for p in study['pairs']:
                checks+=f'<tr><td>{label}: {p["old"]} → {p["new"]}</td>'+''.join(f'<td>{p[k]:.6g}</td>' for k in ('CL_relative_percent','CD_relative_percent','Cp_rms','Cp_p95'))+f'<td>{p["passed"]}</td></tr>'
    fig.tight_layout();fig.savefig(output/'refinement.png',dpi=170);plt.close(fig)
    html=f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Control del método oficial</title>
<style>body{{font:17px system-ui;max-width:1250px;margin:30px auto;padding:15px;color:#183047}}td,th{{padding:10px;border-bottom:1px solid #ccc}}table{{border-collapse:collapse}}img{{width:100%}}</style>
<h1>WingCAD: reproducción y refinamiento con el método oficial</h1>
<p>Control de identidad aprobado: misma malla de 2880 paneles, normales, velocidades, gradiente, Cp y fuerzas. Diferencia máxima registrada: cero. CL={identity['official_CL']:.10f}; CD={identity['official_CD']:.10f}. Esto valida el adaptador estructurado con el método oficial; no valida el método alternativo de mínimos cuadrados ni demuestra convergencia.</p>
<p>WingCAD utiliza su BRep RAE101 y nodos propios por longitud de arco, distribución bounded en el perfil y uniforme en envergadura. Se conserva la organización oficial de dos semialas, offsets opuestos, diagonales estructuradas y todas sus correcciones de presión y fuerza. Frente a los ensayos anteriores cambian tanto la topología como el método: esta comparación no aísla cuál de esos dos cambios explica la mejora.</p>
<p>La segunda serie refina la geometría oficial conservando su distribución original. Las gráficas se muestran separadas. Mismas condiciones: 30 m/s, 4,2°, 1,225 kg/m³. No se ajustan resultados a coeficientes de referencia.</p>
<p>WingCAD cumple todos los criterios: <strong>{studies['WingCAD']['passed']}</strong>. Serie oficial: <strong>{studies['Official']['passed']}</strong>. Dos parejas sucesivas deben cumplir CL ≤1%, CD ≤5%, Cp RMS ≤0,02 y p95 ≤0,05. Dominio local fijo: x/c 0,01–0,99 y eta 0,05–0,95. Todas las fuerzas se incluyen. No se demuestra convergencia puntual de bordes ni una cota de error continuo.</p>
<img src="refinement.png" alt="Refinamientos separados">
<table><tr><th>Caso</th><th>Paneles</th><th>CL</th><th>CD</th><th>Cp mínimo</th><th>x/c del mínimo</th><th>|eta| del mínimo</th></tr>{rows}</table>
<h2>Criterios sin modificar</h2><table><tr><th>Refinamiento</th><th>ΔCL %</th><th>ΔCD %</th><th>Cp RMS</th><th>Cp p95</th><th>Cumple</th></tr>{checks}</table>
<p>Los intervalos oficiales son 8/15, 12/24 y 18/36 (control del perfil/semienvergadura): el primer cambio de envergadura no tiene la misma razón que el segundo. No se calcula orden de convergencia de Richardson.</p>
<p><a href="audit.json">Datos completos y hashes</a> · <a href="coefficients.csv">Tabla CSV</a> · <a href="identity.toml">Control de identidad</a></p></html>'''
    (output/'report.html').write_text(html,encoding='utf-8')
    print(json.dumps({name:dict(pairs=s['pairs'],passed=s['passed']) for name,s in studies.items()},indent=2))


if __name__=='__main__': main()
