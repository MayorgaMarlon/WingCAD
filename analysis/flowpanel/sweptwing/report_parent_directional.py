"""Gate parent linear/quadratic reconstruction against independent refinements."""
from pathlib import Path
import sys,json,tomllib,csv,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_parent_surface import reconstruct
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('names',nargs='*');parser.add_argument('--center',default='c36_s24')
    args=parser.parse_args();base,out=args.base,args.output;out.mkdir(exist_ok=False)
    names=args.names or ['c24_s24','c36_s24','c54_s24','c36_s16','c36_s36']
    chord_center,span_center=args.center.split('_')
    fields={};records={};tests=[];configs=[]
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    for name in names:
        folder=base/name;dest=out/name;dest.mkdir();reconstruct(folder,dest)
        principal=np.loadtxt(dest/'principal.csv',delimiter=',')
        direct=np.loadtxt(folder/'principal_direct.csv',delimiter=',')
        np.testing.assert_allclose(principal,direct,atol=1e-8,rtol=0)
        np.testing.assert_allclose(np.loadtxt(dest/'legacy_gradient.csv',delimiter=','),np.loadtxt(folder/'gradient_direct.csv',delimiter=','),atol=1e-8,rtol=0)
        audit=json.loads((dest/'audit.json').read_text());tests.append(audit)
        source=Path(tomllib.loads((folder/'audit.toml').read_text())['source'])
        configs.append(tomllib.loads((source/'case.toml').read_text()))
        nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
        tri=nodes[cells];centers=tri.mean(axis=1);ids=[]
        for upper in (True,False):
            mask=(centers[:,1]>0)&((centers[:,2]>0)==upper)
            selected=sample_panels(tri[mask],np.flatnonzero(mask)//2,x,eta)
            assert np.isfinite(selected).all();ids.append(selected.astype(int))
        for r in audit['records']:
            method=r['method'];records[name,method]=r
            cp=np.loadtxt(dest/f'{method}_cp.csv',delimiter=',')
            fields[name,method]=cp[np.array(ids)]
    for key in ('source_sha256','speed_mps','aoa_deg','density_kg_m3','sref_m2','bref_m','spacing','span_spacing','contour_metric','triangulation'):
        assert len({c[key] for c in configs})==1,key
    pairs=[]
    for method in ('legacy','quadratic_candidate'):
        chord=sorted([n for n in names if n.endswith('_'+span_center)],key=lambda n:int(n.split('_')[0][1:]))
        span=sorted([n for n in names if n.startswith(chord_center+'_')],key=lambda n:int(n.split('_')[1][1:]))
        assert len(chord)>=3 and len(span)>=3
        for direction,seq in [('chord',chord),('span',span)]:
            for old,new in zip(seq,seq[1:]):
                a,b=records[old,method],records[new,method];diff=fields[new,method]-fields[old,method]
                cl=100*abs(b['CL']/a['CL']-1);cd=100*abs(b['CD']/a['CD']-1)
                rms=float(np.sqrt(np.mean(diff**2)));p95=float(np.quantile(abs(diff),.95))
                pairs.append(dict(method=method,direction=direction,old=old,new=new,CL_percent=cl,CD_percent=cd,Cp_RMS=rms,Cp_p95=p95,
                    passed=cl<=1 and cd<=5 and rms<=.02 and p95<=.05))
    with (out/'refinement.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(pairs[0]));w.writeheader();w.writerows(pairs)
    acceptance={method:{direction:all(r['passed'] for r in [r for r in pairs if r['method']==method and r['direction']==direction][-2:]) for direction in ('chord','span')} for method in ('legacy','quadratic_candidate')}
    (out/'audit.json').write_text(json.dumps(dict(pairs=pairs,manufactured=tests,direct_principal_verified=True,acceptance=acceptance,
        scope='Independent directional refinements; same projected coordinates, no smoothing. Candidate not promoted to production.'),indent=2))
    table=''.join(f"<tr><td>{r['method']}</td><td>{r['direction']} {r['old']} → {r['new']}</td><td>{r['CL_percent']:.4g}</td><td>{r['CD_percent']:.4g}</td><td>{r['Cp_RMS']:.5g}</td><td>{r['Cp_p95']:.5g}</td><td>{r['passed']}</td></tr>" for r in pairs)
    (out/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Parent directional gate</title><style>body{font:18px system-ui;max-width:1300px;margin:35px auto}td,th{padding:8px;border-bottom:1px solid #ddd}</style><h1>Validación direccional del método agrupado</h1><p>Cinco soluciones nuevas del sistema agrupado sobre mallas CAD existentes. Una intensidad por pareja; reconstrucción lineal y cuadrática sobre la misma solución. Velocidad principal contrastada con la salida directa del solucionador.</p><table><tr><th>Método</th><th>Par</th><th>ΔCL %</th><th>ΔCD %</th><th>RMS ΔCp</th><th>p95</th><th>Cumple</th></tr>'''+table+'''</table><p>Criterios originales: 1%, 5%, 0,02 y 0,05; dos pares consecutivos. La estabilización en refinamiento simultáneo no sustituye esta comprobación. No se modifica el ejecutable.</p><a href="audit.json">Auditoría</a> · <a href="refinement.csv">Tabla CSV</a></html>''',encoding='utf-8')
    page=(out/'report.html').read_text(encoding='utf-8').replace('Cinco soluciones nuevas',f'{len(names)} soluciones nuevas')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for col,(direction,seq) in enumerate([('chord',chord),('span',span)]):
        counts=[int(n.split('_')[0 if direction=='chord' else 1][1:]) for n in seq]
        for method in ('legacy','quadratic_candidate'):
            for row,key in enumerate(('CL','CD')):
                ax=axes[row,col]
                ax.plot(counts,[records[n,method][key] for n in seq],'o-',label=method)
                ax.set(xlabel=direction+' intervals',ylabel=key,title=direction+' refinement');ax.grid(alpha=.3);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(out/'directional_coefficients.png',dpi=160);plt.close(fig)
    page=page.replace('</html>','<h2>Coeficientes propios, sin referencia superpuesta</h2><img style="max-width:100%" src="directional_coefficients.png"></html>')
    page=page.replace('</html>','<p>Dos últimos pares por dirección: '+str(acceptance)+'. Cada secuencia mantiene fija la resolución transversal; aprobarlas no demuestra por sí solo un límite conjunto.</p></html>')
    (out/'report.html').write_text(page,encoding='utf-8')
    print(json.dumps(dict(pairs=pairs,acceptance=acceptance),indent=2))

if __name__=='__main__':main()
