"""Independent force replay and readable summary of the completed cross gate."""
from pathlib import Path
import csv,hashlib,json,sys,tomllib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import B,C,Q,L,D,section_samples,section_plot_segments
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    solved,study,out=map(Path,sys.argv[1:4]);out.mkdir(exist_ok=False)
    audit=json.loads((study/'audit.json').read_text());checks=[];hashes={};finest=None
    for case in audit['manufactured']:
        name=case['case'];folder=solved/name;candidate=study/name
        saved=tomllib.loads((folder/'audit.toml').read_text());source=Path(saved['source'])
        assert saved['complete'] and saved['normal_residual']<3e-7
        assert saved['direct_reflection_velocity_error']<1e-8
        for filename,digest in saved['source_hashes'].items():
            path=source/filename;assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
            hashes[str(path)]=digest
        cfg=tomllib.loads((source/'case.toml').read_text())
        nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
        cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1;tri=nodes[cells]
        av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
        cp=np.loadtxt(candidate/'quadratic_candidate_cp.csv',delimiter=',')
        velocity=np.loadtxt(candidate/'quadratic_candidate_velocity.csv',delimiter=',')
        raw=np.loadtxt(candidate/'quadratic_candidate_cp_raw.csv',delimiter=',')
        principal=np.loadtxt(candidate/'principal.csv',delimiter=',')
        direct=np.loadtxt(folder/'principal_direct.csv',delimiter=',')
        np.testing.assert_allclose(principal,direct,atol=1e-8,rtol=0)
        np.testing.assert_allclose(raw,1-np.sum(velocity**2,axis=1)/cfg['speed_mps']**2,atol=1e-12,rtol=0)
        force=-Q*np.repeat(cp,2)[:,None]*av
        record=next(r for r in case['records'] if r['method']=='quadratic_candidate')
        cl=float(force.sum(axis=0)@L/(Q*B*C));cd=float(force.sum(axis=0)@D/(Q*B*C))
        np.testing.assert_allclose([cl,cd],[record['CL'],record['CD']],atol=1e-10,rtol=0)
        assert case['manufactured_slope_max_error']<1e-8 and case['quadratic_fallbacks']==0
        assert case['smooth_quadratic_vector_rms']<case['smooth_linear_vector_rms']
        for path in [folder/'audit.toml',folder/'principal_direct.csv',candidate/'audit.json',candidate/'quadratic_candidate_cp.csv',candidate/'quadratic_candidate_velocity.csv']:
            hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
        checks.append(dict(case=name,triangles=len(cells),CL=cl,CD=cd,normal_residual_mps=saved['normal_residual'],
            principal_replay_max_mps=float(np.max(abs(principal-direct)))))
        if finest is None or len(cells)>len(finest[0]):finest=tri,np.repeat(cp,2),checks[-1],record
    selected=[]
    for direction in ('chord','span'):
        pairs=[r for r in audit['pairs'] if r['method']=='quadratic_candidate' and r['direction']==direction][-2:]
        assert len(pairs)==2
        for r in pairs:
            assert r['CL_percent']<=1 and r['CD_percent']<=5 and r['Cp_RMS']<=.02 and r['Cp_p95']<=.05
        selected.extend(pairs)
    comparison=[dict(case='WingCAD grouped quadratic, finest',panels=finest[2]['triangles'],CL=finest[2]['CL'],CD=finest[2]['CD'])]
    for label,level in [('FLOWPanel tutorial reproduction','coarse'),('FLOWPanel native refined (not converged)','fine')]:
        path=ROOT/f'exports/flowpanel/weber/official_refinement/{level}/coefficients.toml'
        cfg=tomllib.loads(path.read_text());hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
        comparison.append(dict(case=label,panels=cfg['panels'],CL=cfg['CL'],CD=cfg['CD_inviscid']))
    for filename,rows in [('verified_coefficients.csv',checks),('passing_pairs.csv',selected),('reference_comparison.csv',comparison)]:
        with (out/filename).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True,sharey=True)
    for ax,e in zip(axes.flat,[.041,.163,.245,.51]):
        for label,cut in zip(['Upper','Lower'],section_samples(finest[0],finest[1],e)):
            segments=section_plot_segments(cut);ax.plot(segments[:,0],segments[:,1],label=label)
        ax.set(title=f'WingCAD, 2y/b={e}',xlabel='x/c',ylabel='Cp');ax.grid(alpha=.3);ax.legend()
    axes[0,0].invert_yaxis();fig.tight_layout();fig.savefig(out/'wingcad_pressure.png',dpi=170);plt.close(fig)
    summary=dict(verified=True,scope='Engineering stabilization criteria passed in the tested crossed sequences, not proof of a unique joint continuum limit or physical accuracy.',
        chord_sequence='c81_s81 -> c122_s81 -> c183_s81',span_sequence='c122_s36 -> c122_s54 -> c122_s81',
        pressure_sampling='6050 projected x/c, eta points, two right-half surfaces; heights may differ; exact edges excluded from local metric, full wing retained in forces.',
        physical_validation='Pending; parent unknowns/collocation/reconstruction differ from native triangular FLOWPanel. Differences are not attributable solely to CAD geometry.',
        finest=finest[2],Cp_min=finest[3]['Cp_min'],Cp_max=finest[3]['Cp_max'],passing_pairs=selected,
        reference_comparison=comparison,inputs_sha256=hashes,production_changed=False)
    (out/'verification.json').write_text(json.dumps(summary,indent=2))
    table=''.join(f"<tr><td>{r['direction']}: {r['old']} → {r['new']}</td><td>{r['CL_percent']:.3f}</td><td>{r['CD_percent']:.3f}</td><td>{r['Cp_RMS']:.5f}</td><td>{r['Cp_p95']:.5f}</td></tr>" for r in selected)
    refs=''.join(f"<tr><td>{r['case']}</td><td>{r['panels']}</td><td>{r['CL']:.7f}</td><td>{r['CD']:.7f}</td></tr>" for r in comparison)
    (out/'report.html').write_text('''<!doctype html><html lang="es"><meta charset="utf-8"><title>WingCAD: estabilización verificada</title><style>body{font:18px system-ui;max-width:1200px;margin:36px auto;padding:0 20px}td,th{padding:10px;border-bottom:1px solid #ddd}img{max-width:100%}.note{background:#fff3d9;padding:18px}</style>
    <h1>WingCAD: criterios de estabilización superados</h1><p>Método agrupado con reconstrucción cuadrática. Dos últimos refinamientos consecutivos aprobados en cada secuencia analizada.
    Criterios sin modificar: ΔCL ≤ 1 %, ΔCD ≤ 5 %, RMS ΔCp ≤ 0,02 y p95 ≤ 0,05.</p>
    <table><tr><th>Refinamiento</th><th>ΔCL %</th><th>ΔCD %</th><th>RMS ΔCp</th><th>p95</th></tr>'''+table+'''</table>
    <h2>Comparación de coeficientes</h2><table><tr><th>Caso</th><th>Triángulos</th><th>CL</th><th>CD inviscido</th></tr>'''+refs+'''</table>
    <p class="note">La estabilidad numérica no demuestra exactitud física ni coincidencia con FLOWPanel. El método agrupado cambia incógnitas, colocación y reconstrucción respecto al tutorial triangular.
    El refinamiento de cuerda fija 81 intervalos de semienvergadura; el de envergadura fija 122 de cuerda. No se ha demostrado un límite conjunto independiente de todas las trayectorias.</p>
    <h2>Presión propia, sin referencia superpuesta</h2><img src="wingcad_pressure.png" alt="Presión de WingCAD por secciones">
    <p>Se conservan valores constantes por panel; no se suavizan curvas ni se recortan presiones. Las fuerzas incluyen toda el ala.
    La métrica local usa 6.050 posiciones proyectadas; no incluye los bordes exactos y las alturas físicas pueden variar entre mallas.</p>
    <p>Verificados: hashes de mallas, residuo normal, reflexión, velocidad principal directa, identidad de Bernoulli, fuerzas integradas y pruebas de derivadas conocidas.
    No se cambia el ejecutable ni el método predeterminado.</p>
    <a href="verification.json">Auditoría reproducible</a> · <a href="passing_pairs.csv">Refinamientos CSV</a> · <a href="reference_comparison.csv">Comparación CSV</a></html>''',encoding='utf-8')
    print(json.dumps({k:v for k,v in summary.items() if k!='inputs_sha256'},indent=2))

if __name__=='__main__':main()
