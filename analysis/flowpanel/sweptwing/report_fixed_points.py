"""Fixed physical target controls and explicitly nonconverged reference comparison."""
from pathlib import Path
import sys,json,tomllib,hashlib,argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields

def vrms(a):return float(np.sqrt(np.mean(np.sum(a*a,axis=-1))))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study',default='fixed_points_control')
    args=parser.parse_args()
    base=ROOT/'exports/flowpanel/weber';source=base/args.study
    prep=json.loads((source/'preparation.json').read_text());names=[r['case'] for r in prep['cases']]
    free=30*np.array([np.cos(np.deg2rad(4.2)),0,np.sin(np.deg2rad(4.2))]);data={};coeff=[]
    reference=tomllib.loads((base/'official_refinement/coarse/coefficients.toml').read_text())
    for meta in prep['cases']:
        name=meta['case'];folder=source/name
        assert tomllib.loads((folder/'audit.toml').read_text())['complete']
        vtk=ROOT/meta['source'];assert hashlib.sha256(vtk.read_bytes()).hexdigest()==meta['sha256']
        cfg=tomllib.loads((vtk.parent/'coefficients.toml').read_text())
        for key in ('speed_mps','aoa_deg','density_kg_m3'):assert cfg[key]==reference[key]
        def read(label):return np.loadtxt(folder/(label+'.csv'),delimiter=',')
        actual=read('actual_induced')+read('actual_gradient')+free
        data[name]=dict(actual=actual,induced=read('actual_induced'),gradient=read('actual_gradient'),Cp=1-np.sum(actual**2,axis=1)/900,
            smooth_exact=read('smooth_induced')+read('smooth_exact'),
            smooth_approx=read('smooth_induced')+read('smooth_approx'))
        if name=='c36_s24':
            _,_,f=load_fields(vtk);ids=read('selected').astype(int)
            np.testing.assert_allclose(actual,f['U'][ids],atol=1e-7,rtol=0)
        coeff.append(dict(case=name,panels=cfg['panels'],CL=cfg['CL'],CD=cfg['CD_inviscid'],CL_difference_percent=100*(cfg['CL']/reference['CL']-1),CD_difference_percent=100*(cfg['CD_inviscid']/reference['CD_inviscid']-1)))
    rows=[]
    for old,new in zip(names,names[1:]):
        a=data[old];b=data[new]
        delta=b['Cp']-a['Cp']
        rows.append(dict(old=old,new=new,actual_velocity_change_RMS_mps=vrms(b['actual']-a['actual']),raw_Cp_change_RMS=float(np.sqrt(np.mean(delta*delta))),raw_Cp_change_p95=float(np.quantile(abs(delta),.95)),smooth_exact_change_RMS_mps=vrms(b['smooth_exact']-a['smooth_exact']),smooth_approx_change_RMS_mps=vrms(b['smooth_approx']-a['smooth_approx'])))
        contributions={k:-np.sum((a['actual']+b['actual'])*(b[k]-a[k]),axis=1)/900 for k in ('induced','gradient')}
        np.testing.assert_allclose(sum(contributions.values()),delta,atol=1e-10,rtol=0)
        rows[-1].update({k+'_Cp_contribution_RMS':float(np.sqrt(np.mean(v*v))) for k,v in contributions.items()})
    out=Path(__file__).parent/'results'/args.study;out.mkdir(parents=True,exist_ok=False)
    note='Fixed-point Cp is a diagnostic Bernoulli evaluation, with original piecewise-constant gradients and no new TE averaging. CL/CD are unchanged original full-panel force integrals, not reintegrated from these targets. Fixed targets do not cure discontinuous discrete fields or prove convergence. Reference uses the official geometry/mesh and native pressure method; WingCAD uses independent CAD and LS pressure.'
    (out/'audit.json').write_text(json.dumps(dict(fixed_point_pairs=rows,coefficients=coeff,reference=reference,preparation=prep,note=note),indent=2))
    fig,axes=plt.subplots(1,2,figsize=(12,4));labels=[r['case'] for r in coeff]+['FLOWPanel reference']
    for ax,key,rkey in zip(axes,('CL','CD'),('CL','CD_inviscid')):
        ax.bar(labels,[r[key] for r in coeff]+[reference[rkey]],color=['steelblue']*3+['gray']);ax.set(ylabel=key);ax.tick_params(axis='x',rotation=15)
    fig.tight_layout();fig.savefig(out/'coefficients.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4))
    for key,label in [('smooth_exact_change_RMS_mps','Prescribed + exact gradient'),('smooth_approx_change_RMS_mps','Prescribed + LS gradient'),('actual_velocity_change_RMS_mps','Saved wing solution')]:
        ax.plot([1,2],[r[key] for r in rows],'o-',label=label)
    ax.set(xlabel='Span refinement pair',ylabel='RMS velocity change (m/s)',xticks=[1,2]);ax.legend();ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(out/'fixed_changes.png',dpi=160);plt.close(fig)
    table='<table><tr><th>Case</th><th>Panels</th><th>CL</th><th>CD inviscid</th><th>CL difference %</th><th>CD difference %</th></tr>'
    for r in coeff:table+='<tr>'+''.join('<td>'+(f'{r[k]:.6g}' if isinstance(r[k],float) else str(r[k]))+'</td>' for k in ('case','panels','CL','CD','CL_difference_percent','CD_difference_percent'))+'</tr>'
    table+=f'<tr><td>FLOWPanel reproduced reference</td><td>{reference["panels"]}</td><td>{reference["CL"]:.6f}</td><td>{reference["CD_inviscid"]:.6f}</td><td>—</td><td>—</td></tr><tr><td>Tutorial rounded values supplied</td><td>—</td><td>0.272</td><td>0.0066</td><td>—</td><td>—</td></tr></table>'
    controls='<table><tr><th>Pair</th><th>Raw Cp RMS</th><th>Raw Cp p95</th><th>Velocity RMS m/s</th></tr>'
    for r in rows:controls+=f'<tr><td>{r["old"]} → {r["new"]}</td><td>{r["raw_Cp_change_RMS"]:.7g}</td><td>{r["raw_Cp_change_p95"]:.7g}</td><td>{r["actual_velocity_change_RMS_mps"]:.7g}</td></tr>'
    (out/'report.html').write_text('<!doctype html><html lang="es"><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1250px;margin:35px auto}td,th{padding:10px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>WingCAD / FLOWPanel: comparación y control en puntos idénticos</h1><p><strong>Resultados preliminares: no hay convergencia demostrada.</strong> 30 m/s, 4,2°, 1,225 kg/m³. Referencia local previamente reproducida; no se ejecutó de nuevo el tutorial.</p>'+table+'<img src="coefficients.png"><h2>2322 posiciones físicas idénticas</h2><p>Los puntos pertenecen a la misma superficie facetada en las tres mallas: distancia al plano menor que 1,8e-16 m. La velocidad original de la malla intermedia se reproduce dentro de 1e-7 m/s.</p>'+controls+'</table><img src="fixed_changes.png"><p>'+note+'</p><p>Las diferencias porcentuales son respecto de la referencia reproducida, no errores frente a una solución exacta. La coincidencia de parámetros geométricos no implica igualdad de discretización o tratamiento de presión.</p><a href="audit.json">Datos completos</a>',encoding='utf-8')
    print(json.dumps(dict(pairs=rows,coefficients=coeff),indent=2))
    if args.study=='clear_fixed_points_control':
        selection=json.loads((base/'clear_target_selection/selection.json').read_text())
        for path,sha in selection['inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==sha
        (out/'selection.json').write_text(json.dumps(selection,indent=2))
        report=out/'report.html';html=report.read_text(encoding='utf-8')
        html=html.replace('2322 posiciones',str(selection['retained'])+' posiciones')
        coverage='<h2>Selección geométrica previa</h2><p>1.168 de 2.322 candidatos; 584 por cara. Distancia mínima real a aristas: 0,209 mm. No se eliminaron paneles de fuerzas. Este dominio restringido no sustituye los criterios originales de convergencia.</p><a href="selection.json">Cobertura y distancias por malla</a>'
        report.write_text(html+coverage,encoding='utf-8')
if __name__=='__main__':main()
