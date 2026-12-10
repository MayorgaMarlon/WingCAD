"""Freeze native-route inputs and assess saved refinement and local pressure peaks."""
from pathlib import Path
import sys,json,tomllib,hashlib,csv
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,section_samples,section_plot_segments,L,D,Q,B,C
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=False)
    base=ROOT/'exports/flowpanel/weber'
    criteria=json.loads((base/'cad_official_method/criteria.json').read_text())
    hashes={};cases=[];pairs=[];sampled={};fine={};peaks=[]
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    for route,study,sub in [('WingCAD_native','cad_official_method','results'),('FLOWPanel_native','official_refinement','')]:
        previous=None
        for level in ['coarse','medium','fine']:
            folder=base/study/level/sub
            cfg=tomllib.loads((folder/'coefficients.toml').read_text())
            assert (cfg['speed_mps'],cfg['aoa_deg'],cfg['density_kg_m3'])==(30.,4.2,1.225)
            assert cfg['pressure_reconstruction']=='legacy_flowpanel'
            for file in ['coefficients.toml','wing_L.vtk','wing_R.vtk']:
                hashes[str((folder/file).relative_to(ROOT))]=hashlib.sha256((folder/file).read_bytes()).hexdigest()
            halves=[read_vtk(folder/f'wing_{side}.vtk') for side in ['L','R']]
            tri,cp,forces=[np.concatenate([h[i] for h in halves]) for i in range(3)]
            center=tri.mean(axis=1);areas=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2
            np.testing.assert_allclose([forces.sum(axis=0)@L/(Q*B*C),forces.sum(axis=0)@D/(Q*B*C)], [cfg['CL'],cfg['CD_inviscid']],atol=1e-9,rtol=0)
            value=np.array([sample_panels(tri[m],cp[m],x,eta) for upper in [True,False]
                for m in [(center[:,1]>0)&((center[:,2]>0)==upper)]])
            assert np.isfinite(value).all();sampled[route,level]=value
            # Fixed diagnostic threshold; retain all cells in every force integral.
            extreme=cp < -2
            for idx in np.argsort(cp)[:10]:
                peaks.append(dict(route=route,level=level,triangle=int(idx),Cp=float(cp[idx]),
                    x_over_c=float((center[idx,0]-abs(center[idx,1]))/C),abs_eta=float(2*abs(center[idx,1])/B),area_m2=float(areas[idx])))
            r=dict(route=route,level=level,triangles=len(cp),CL=cfg['CL'],CD=cfg['CD_inviscid'],Cp_min=float(cp.min()),
                   Cp_below_minus2_count=int(extreme.sum()),extreme_area_fraction=float(areas[extreme].sum()/areas.sum()),
                   extreme_CL=float(forces[extreme].sum(axis=0)@L/(Q*B*C)),extreme_CD=float(forces[extreme].sum(axis=0)@D/(Q*B*C)))
            cases.append(r)
            if previous is not None:
                d=value-sampled[route,previous['level']]
                metrics=dict(CL_relative_percent=100*abs(r['CL']/previous['CL']-1),CD_relative_percent=100*abs(r['CD']/previous['CD']-1),Cp_rms=float(np.sqrt(np.mean(d*d))),Cp_p95=float(np.quantile(abs(d),.95)))
                pairs.append(dict(route=route,old=previous['level'],new=level,**metrics,
                    passed=all(metrics[k]<=criteria[k] for k in metrics)))
            previous=r
            if level=='fine':fine[route]=(tri,cp)
    acceptance={route:all(p['passed'] for p in pairs if p['route']==route) and sum(p['route']==route for p in pairs)>=criteria['required_successive_passing_pairs'] for route in fine}
    for file,data in [('coefficients.csv',cases),('refinement.csv',pairs),('pressure_peaks.csv',peaks)]:
        with (out/file).open('w',newline='',encoding='utf-8') as stream:
            w=csv.DictWriter(stream,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    # Separate panels, no reference overlay or smoothing of cell pressure.
    fig,axes=plt.subplots(4,2,figsize=(12,12),sharex=True,sharey=True)
    for col,(route,(tri,cp)) in enumerate(fine.items()):
        for row,e in enumerate([.041,.163,.245,.51]):
            ax=axes[row,col]
            for label,cut in zip(['Upper','Lower'],section_samples(tri,cp,e)):
                segments=section_plot_segments(cut);ax.plot(segments[:,0],segments[:,1],label=label)
            ax.set(title=f'{route}, η={e}',xlabel='x/c',ylabel='Cp');ax.grid(True,alpha=.3);ax.legend(fontsize=8)
    axes[0,0].invert_yaxis();fig.tight_layout();fig.savefig(out/'separate_sections.png',dpi=160);plt.close(fig)
    manifest=dict(method='One unknown per triangle; coupled split half-wings; native FLOWPanel gradient, Cp and force corrections; no parent grouping.',
        conditions=dict(speed_mps=30.,aoa_deg=4.2,density_kg_m3=1.225,span_m=B,chord_m=C),criteria=criteria,
        inputs_sha256=hashes,acceptance=acceptance,cases=cases,pairs=pairs,
        note='Saved simulations re-audited, not new solves. Geometry and mesh distributions remain independent. Same projected x/c,eta; not necessarily identical z. Cp<-2 is diagnostic, not a rejection or clipping threshold.')
    (out/'frozen_study.json').write_text(json.dumps(manifest,indent=2))
    table=''.join(f"<tr><td>{r['route']}</td><td>{r['triangles']}</td><td>{r['CL']:.9g}</td><td>{r['CD']:.9g}</td><td>{r['Cp_min']:.6g}</td><td>{r['extreme_CD']:.6g}</td></tr>" for r in cases)
    checks=''.join(f"<tr><td>{r['route']}: {r['old']} → {r['new']}</td><td>{r['CL_relative_percent']:.5g}</td><td>{r['CD_relative_percent']:.5g}</td><td>{r['Cp_rms']:.5g}</td><td>{r['Cp_p95']:.5g}</td><td>{r['passed']}</td></tr>" for r in pairs)
    (out/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Referencia triangular nativa congelada</title>
    <style>body{{font:18px system-ui;max-width:1250px;margin:40px auto}}img{{max-width:100%}}td,th{{padding:9px;border-bottom:1px solid #ddd;text-align:left}}</style>
    <h1>Ruta triangular nativa: comparación congelada</h1>
    <p>Método, condiciones, criterios y hashes de entradas en frozen_study.json. Se verifican resultados guardados; no se ejecutan nuevas simulaciones ni se cambia el programa.</p>
    <p>Criterios sin modificar: ΔCL≤1 %, ΔCD≤5 %, RMS ΔCp≤0,02, p95≤0,05; dos pares finales consecutivos.
    WingCAD: {acceptance['WingCAD_native']}. FLOWPanel: {acceptance['FLOWPanel_native']}.</p>
    <table><tr><th>Ruta</th><th>Triángulos</th><th>CL</th><th>CD</th><th>Cp mínimo</th><th>Contribución CD de Cp&lt;−2</th></tr>{table}</table>
    <table><tr><th>Refinamiento</th><th>ΔCL %</th><th>ΔCD %</th><th>RMS ΔCp</th><th>p95</th><th>Cumple</th></tr>{checks}</table>
    <p>El umbral Cp&lt;−2 sirve únicamente para localizar valores extremos. No se eliminan puntos ni fuerzas y no se impone un límite físico universal a Cp.</p>
    <h2>Presión por secciones, mallas finas, sin superposición entre rutas</h2><img src="separate_sections.png" alt="Secciones de presión nativas separadas">
    <p>Comparación local en 6.050 puntos proyectados: x/c∈[0,01;0,99], η∈[0,05;0,95], superior/inferior de semiala derecha.
    No incluye los bordes exactos ni demuestra convergencia puntual o exactitud continua.</p>
    <a href="frozen_study.json">Configuración y auditoría</a> · <a href="pressure_peaks.csv">Ubicación de picos</a> · <a href="refinement.csv">Refinamiento CSV</a></html>''',encoding='utf-8')
    print(json.dumps(dict(acceptance=acceptance,cases=cases,pairs=pairs,finest_peaks=[p for p in peaks if p['level']=='fine'][:3]),indent=2))


if __name__=='__main__':main()
