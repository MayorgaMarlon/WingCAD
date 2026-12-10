"""Fixed-potential gradient sensitivity; original convergence thresholds retained."""
import csv
import json
from pathlib import Path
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
    output=Path(__file__).parent/'results/structured_gradient_replay';output.mkdir(parents=True,exist_ok=True)
    criteria=json.loads((base/'cad_official_method/criteria.json').read_text())
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    studies={};rows=[]
    for geometry in ('cad','official'):
        for method in ('native_replay','no_forced_cellTE','sharpTE','cell_only','constant_consistent','tangent_consistent'):
            cases={};samples={}
            for level in ('coarse','medium','fine'):
                folder=base/'structured_gradient_replay'/f'{geometry}_{level}'/method
                cfg=tomllib.loads((folder/'coefficients.toml').read_text())
                halves=[read_vtk(folder/f'wing_{side}.vtk') for side in ('L','R')]
                tri,cp,force=(np.concatenate([h[i] for h in halves]) for i in range(3))
                np.testing.assert_allclose([force.sum(axis=0)@L/(Q*B*C),force.sum(axis=0)@D/(Q*B*C)],
                                          [cfg['CL'],cfg['CD_inviscid']],rtol=1e-7)
                if method=='native_replay':
                    old=base/('cad_official_method' if geometry=='cad' else 'official_refinement')/level
                    if geometry=='cad':old=old/'results'
                    original=tomllib.loads((old/'coefficients.toml').read_text())
                    np.testing.assert_allclose([cfg['CL'],cfg['CD_inviscid']],[original['CL'],original['CD_inviscid']],atol=1e-10,rtol=0)
                    for side,half in zip(('L','R'),halves):
                        ref=read_vtk(old/f'wing_{side}.vtk')
                        np.testing.assert_allclose(half[1],ref[1],atol=1e-8,rtol=0)
                centers=tri.mean(axis=1);v=[]
                if method=='constant_consistent':
                    locations=[]
                    for side in ('L','R'):
                        nodes,cells,fields=load_fields(folder/f'wing_{side}.vtk')
                        _,_,native=load_fields(folder.parent/'native_replay'/f'wing_{side}.vtk')
                        delta=np.linalg.norm(fields['Ugradmu']-native['Ugradmu'],axis=1)
                        edges={}
                        for i,cell in enumerate(cells):
                            for a,b in zip(cell,np.roll(cell,-1)):
                                edges.setdefault(tuple(sorted((a,b))),[]).append(i)
                        boundary={i for pair in edges.values() if len(pair)==1 for i in pair}
                        for i in np.flatnonzero(delta>1e-7):
                            assert i in boundary, 'Unexpected interior correction'
                            xyz=nodes[cells[i]].mean(axis=0)
                            locations.append(dict(side=side,cell=int(i),x_c=float((xyz[0]-abs(xyz[1]))/C),
                                                  eta=float(2*xyz[1]/B),gradient_change_mps=float(delta[i])))
                    cfg['modified_boundary_cells']=locations
                for sign in (1,-1):
                    mask=(centers[:,1]>0)&(centers[:,2]*sign>0)
                    v.append(sample_panels(tri[mask],cp[mask],x,eta))
                samples[level]=np.array(v);assert np.isfinite(samples[level]).all()
                cases[level]=cfg
                rows.append([geometry,method,level,cfg['panels'],cfg['CL'],cfg['CD_inviscid'],cfg['Cp_min']])
            pairs=[]
            for old,new in (('coarse','medium'),('medium','fine')):
                delta=samples[new]-samples[old]
                m=dict(CL_relative_percent=100*abs(cases[new]['CL']/cases[old]['CL']-1),
                       CD_relative_percent=100*abs(cases[new]['CD_inviscid']/cases[old]['CD_inviscid']-1),
                       Cp_rms=float(np.sqrt(np.mean(delta**2))),Cp_p95=float(np.quantile(abs(delta),.95)))
                pairs.append(dict(old=old,new=new,**m,passed=all(v<=criteria[k] for k,v in m.items())))
            studies[f'{geometry}/{method}']=dict(cases=cases,pairs=pairs,passed=all(p['passed'] for p in pairs))
    (output/'audit.json').write_text(json.dumps(dict(criteria=criteria,studies=studies,
        inputs=json.loads((base/'structured_gradient_replay/inputs.json').read_text())),indent=2))
    with (output/'coefficients.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['geometry','method','level','panels','CL','CD','Cp_min']);w.writerows(rows)
    table=''
    for name,s in studies.items():
        p=s['pairs'][-1];c=s['cases']['fine']
        table+=f'<tr><td>{name}</td>'+''.join(f'<td>{v:.6g}</td>' for v in [c['CL'],c['CD_inviscid'],c['Cp_min'],p['CL_relative_percent'],p['CD_relative_percent'],p['Cp_rms'],p['Cp_p95']])+f'<td>{s["passed"]}</td></tr>'
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    for col,geom in enumerate(('cad','official')):
        for row,key in enumerate(('CD_inviscid','Cp_min')):
            for method in ('native_replay','constant_consistent','tangent_consistent'):
                cases=studies[f'{geom}/{method}']['cases']
                axes[row,col].plot([v['panels'] for v in cases.values()],[v[key] for v in cases.values()],'o-',label=method)
            axes[row,col].set(title=f'{geom}: {key}',xlabel='Panels',ylabel=key)
            axes[row,col].grid(alpha=.3);axes[row,col].legend()
    fig.tight_layout();fig.savefig(output/'boundary_consistency.png',dpi=170);plt.close(fig)
    html=f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Diagnóstico de velocidad superficial</title>
<style>body{{font:16px system-ui;max-width:1450px;margin:30px auto;padding:15px}}td,th{{padding:10px;border-bottom:1px solid #ccc}}table{{border-collapse:collapse}}</style>
<h1>Reconstrucción de velocidad: misma malla y potencial</h1>
<p>Se conservan Gamma resuelto, velocidad principal, malla y correcciones oficiales de Cp y fuerza. Sólo cambia el gradiente superficial. La reproducción nativa se contrasta con los resultados originales panel por panel antes de interpretar las variantes. Son diagnósticos, no nuevos solves ni cambios del método de producción.</p>
<p>native_replay: método oficial. no_forced_cellTE: desactiva únicamente la imposición del gradiente centrado en celdas junto al borde de salida. sharpTE: opción oficial de borde agudo en la reconstrucción nodal. cell_only: gradiente centrado en celdas en toda la superficie.</p>
<p>constant_consistent: diagnóstico experimental H(Gamma) − Gamma H(1), que anula la respuesta a un campo constante. Se verifica invariancia ante sumar una constante. No equivale a demostrar que cambiar Gamma mantenga el mismo problema físico de una lámina abierta; sólo prueba la consistencia del operador local de derivación. No se habilita en producción.</p>
<p>tangent_consistent: normalización geométrica de la respuesta a coordenadas tangenciales; usa mínimos cuadrados locales si la matriz es singular o su condición excede 100. Mantiene el potencial resuelto, la velocidad principal y las correcciones de Cp y fuerza. Es experimental y tampoco se habilita en producción. <a href="../structured_affine_validation/report.html">Validación de derivadas</a>.</p>
<p>La auditoría comprueba que los cambios de gradiente mayores que 1e-7 m/s están en triángulos con aristas sin vecino. Sus posiciones se guardan en el JSON. Eliminar la respuesta a constantes no demuestra exactitud para campos lineales ni valida toda la condición de borde.</p>
<img src="boundary_consistency.png" alt="Diagnóstico separado por geometría" style="width:100%">
<p>Las diferencias corresponden al último refinamiento. La última columna exige dos parejas sucesivas con CL ≤1%, CD ≤5%, Cp RMS ≤0,02 y p95 ≤0,05. Mismo dominio interior, sin recortes ni ajuste a referencia.</p>
<table><tr><th>Geometría / método</th><th>CL fino</th><th>CD fino</th><th>Cp mínimo</th><th>ΔCL %</th><th>ΔCD %</th><th>Cp RMS</th><th>Cp p95</th><th>Dos parejas cumplen</th></tr>{table}</table>
<p><a href="audit.json">Auditoría completa</a> · <a href="coefficients.csv">Todas las resoluciones CSV</a></p></html>'''
    (output/'report.html').write_text(html,encoding='utf-8')
    print(json.dumps({k:dict(last=v['pairs'][-1],passed=v['passed']) for k,v in studies.items()},indent=2))


if __name__=='__main__':main()
