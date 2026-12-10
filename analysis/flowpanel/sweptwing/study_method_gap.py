"""Compare saved native/CAD-native/grouped routes; no causal attribution to geometry alone."""
from pathlib import Path
import sys,json,tomllib,csv,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,L,D,Q,B,C
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    base=ROOT/'exports/flowpanel/weber';out=Path(sys.argv[1]);out.mkdir(exist_ok=False)
    rows=[];datasets={};hashes={}
    for route,study,sub in [('official','official_refinement',''),('cad_native','cad_official_method','results')]:
        for level in ['coarse','medium','fine']:
            folder=base/study/level/sub;cfg=tomllib.loads((folder/'coefficients.toml').read_text())
            assert (cfg['speed_mps'],cfg['aoa_deg'],cfg['density_kg_m3'])==(30.,4.2,1.225)
            halves=[read_vtk(folder/f'wing_{s}.vtk') for s in ('L','R')]
            tri,cp,force=[np.concatenate([h[k] for h in halves]) for k in range(3)]
            cl=force.sum(axis=0)@L/(Q*B*C);cd=force.sum(axis=0)@D/(Q*B*C)
            np.testing.assert_allclose([cl,cd],[cfg['CL'],cfg['CD_inviscid']],atol=1e-9,rtol=0)
            rows.append(dict(route=route,level=level,triangles=len(tri),CL=float(cl),CD=float(cd),Cp_min=float(cp.min())))
            if level=='fine':datasets[route]=(tri,cp,force)
            for f in ['coefficients.toml','wing_L.vtk','wing_R.vtk']:
                hashes[str(folder/f)]=hashlib.sha256((folder/f).read_bytes()).hexdigest()
    for name in ['c24_s16','c36_s24','c54_s36','c81_s54','c122_s81']:
        folder=base/'parent_reconstruction_20261028'/name
        audit=json.loads((folder/'audit.json').read_text())
        for record in audit['records']:
            route='parent_'+record['method'];rows.append(dict(route=route,level=name,triangles=audit['triangles'],CL=record['CL'],CD=record['CD'],Cp_min=record['Cp_min']))
            if name=='c54_s36':
                saved=tomllib.loads((base/'parent_panel_control'/name/'audit.toml').read_text())
                source=Path(saved['source']);nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
                cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1;tri=nodes[cells]
                cp=np.repeat(np.loadtxt(folder/(record['method']+'_cp.csv'),delimiter=','),2)
                force=-Q*cp[:,None]*np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
                np.testing.assert_allclose([force.sum(axis=0)@L/(Q*B*C),force.sum(axis=0)@D/(Q*B*C)], [record['CL'],record['CD']],atol=1e-9,rtol=0)
                datasets[route]=(tri,cp,force)
            for f in ['audit.json',record['method']+'_cp.csv']:
                hashes[str(folder/f)]=hashlib.sha256((folder/f).read_bytes()).hexdigest()
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25));samples={};regions=[]
    for route,(tri,cp,force) in datasets.items():
        centers=tri.mean(axis=1)
        samples[route]=np.array([sample_panels(tri[m],cp[m],x,eta) for upper in (True,False)
            for m in [(centers[:,1]>0)&((centers[:,2]>0)==upper)]])
        assert np.isfinite(samples[route]).all()
        xc=(centers[:,0]-abs(centers[:,1]))/C;span=2*abs(centers[:,1])/B
        # Nonoverlapping partition: span bands first, chord bands within the remaining span.
        masks={'root':span<.1,'tip':span>.9,'leading_edge':(span>=.1)&(span<=.9)&(xc<.05),
            'trailing_edge':(span>=.1)&(span<=.9)&(xc>.95),'interior':(span>=.1)&(span<=.9)&(xc>=.05)&(xc<=.95)}
        assert np.all(sum(m.astype(int) for m in masks.values())==1)
        for region,mask in masks.items():
            regions.append(dict(route=route,region=region,CL=float(force[mask].sum(axis=0)@L/(Q*B*C)),CD=float(force[mask].sum(axis=0)@D/(Q*B*C))))
    comparison=[]
    for a,b in [('official','cad_native'),('cad_native','parent_legacy'),('parent_legacy','parent_quadratic_candidate')]:
        ra=next(r for r in rows if r['route']==a and r['triangles']==15552)
        rb=next(r for r in rows if r['route']==b and r['triangles']==15552)
        delta=samples[b]-samples[a]
        comparison.append(dict(old=a,new=b,CL_percent=100*(rb['CL']/ra['CL']-1),CD_percent=100*(rb['CD']/ra['CD']-1),Cp_RMS=float(np.sqrt(np.mean(delta**2))),Cp_p95=float(np.quantile(abs(delta),.95))))
    refinement=[]
    for route in ['official','cad_native']:
        rs=[r for r in rows if r['route']==route]
        for a,b in zip(rs,rs[1:]):refinement.append(dict(route=route,old=a['triangles'],new=b['triangles'],CL_percent=100*(b['CL']/a['CL']-1),CD_percent=100*(b['CD']/a['CD']-1)))
    for filename,data in [('coefficients.csv',rows),('regions_15552.csv',regions),('route_comparison_15552.csv',comparison)]:
        with (out/filename).open('w',newline='',encoding='utf-8') as stream:
            w=csv.DictWriter(stream,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for ax,route in zip(axes.flat,['official','cad_native','parent_legacy','parent_quadratic_candidate']):
        rs=[r for r in rows if r['route']==route]
        ax.plot([r['triangles'] for r in rs],[r['CD'] for r in rs],'o-');ax.set(title=route,xscale='log',xlabel='Triangles',ylabel='Inviscid CD');ax.grid(True,alpha=.3)
    fig.tight_layout();fig.savefig(out/'separate_refinements.png',dpi=160);plt.close(fig)
    table=''.join(f"<tr><td>{r['route']}</td><td>{r['triangles']}</td><td>{r['CL']:.9g}</td><td>{r['CD']:.9g}</td><td>{r['Cp_min']:.6g}</td></tr>" for r in rows)
    ctable=''.join(f"<tr><td>{r['old']} → {r['new']}</td><td>{r['CL_percent']:.5g}</td><td>{r['CD_percent']:.5g}</td><td>{r['Cp_RMS']:.5g}</td></tr>" for r in comparison)
    (out/'audit.json').write_text(json.dumps(dict(coefficients=rows,comparison=comparison,refinement=refinement,regions=regions,inputs_sha256=hashes),indent=2))
    (out/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Diferencias entre rutas</title>
    <style>body{{font:18px system-ui;max-width:1250px;margin:40px auto}}img{{max-width:100%}}td,th{{padding:9px;border-bottom:1px solid #ddd;text-align:left}}</style>
    <h1>FLOWPanel oficial, CAD con método nativo y método agrupado</h1>
    <p>Mismas dimensiones nominales y condiciones: RAE101, 2,4892 m, cuerda 0,49784 m, 45°; 30 m/s, 4,2°, 1,225 kg/m³.
    Se reutilizan resultados guardados y se verifican sus fuerzas integradas. No son nuevas simulaciones.</p>
    <img src="separate_refinements.png" alt="Refinamientos separados por ruta">
    <table><tr><th>Ruta</th><th>Triángulos</th><th>CL</th><th>CD</th><th>Cp mínimo</th></tr>{table}</table>
    <h2>Comparación con 15.552 triángulos</h2>
    <table><tr><th>Cambio de ruta</th><th>ΔCL %</th><th>ΔCD %</th><th>RMS diferencia Cp</th></tr>{ctable}</table>
    <p>El mismo número de triángulos no implica los mismos nodos ni igual número de incógnitas.
    Oficial → CAD nativo cambia geometría discretizada y distribución de malla.
    CAD nativo → agrupado cambia también conexión de raíz, diagonales, incógnitas, colocación y reconstrucción.
    Solo original agrupado → cuadrático mantiene la solución y cambia la reconstrucción tangencial.</p>
    <p>Cp se compara sin suavizado en los mismos x/c y 2y/b proyectados sobre ambas superficies de la semiala derecha.
    No permite atribuir toda la diferencia a una sola causa ni considerar la referencia fina como solución exacta.</p>
    <a href="coefficients.csv">Coeficientes</a> · <a href="regions_15552.csv">Fuerzas regionales</a> · <a href="audit.json">Auditoría</a></html>''',encoding='utf-8')
    print(json.dumps(dict(comparison=comparison,refinement=refinement,regions=regions),indent=2))


if __name__=='__main__':main()
