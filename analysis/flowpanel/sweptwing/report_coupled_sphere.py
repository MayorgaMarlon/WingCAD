"""Summarize full-chain sphere validation; never infer wing convergence."""
from pathlib import Path
import csv
import json
import shutil
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    root=Path(__file__).resolve().parents[3]
    source=root/'exports/flowpanel/weber/sphere_coupled_validation/audit.toml'
    data=tomllib.loads(source.read_text());assert data['complete']
    output=Path(__file__).parent/'results/sphere_coupled_validation';output.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(source,output/'audit.toml')
    seam_source=root/'exports/flowpanel/weber/sphere_seam_validation.toml'
    seam=tomllib.loads(seam_source.read_text())
    shutil.copyfile(seam_source,output/'seam.toml')
    rows=data['cases'];methods=sorted({r['method'] for r in rows})
    previous=tomllib.loads((Path(__file__).parent/'results/directional/sphere_validation_refined.toml').read_text())['cases']
    for old in previous:
        new=next(r for r in rows if r['method']=='least_squares' and r['panels']==old['panels'])
        np.testing.assert_allclose(new['Cp_RMS_error'],old['Cp_RMS_error'],rtol=1e-7,atol=1e-10)
    summary={};fig,axes=plt.subplots(1,2,figsize=(12,5))
    for method in methods:
        selected=sorted((r for r in rows if r['method']==method),key=lambda r:r['panels'])
        errors=[r['Cp_RMS_error'] for r in selected]
        summary[method]=dict(Cp_validation_passed=bool(all(np.diff(errors)<0) and errors[-1]<data['Cp_RMS_limit']),
                             finest=selected[-1])
        for ax,key in zip(axes,('velocity_vector_RMS_error','Cp_RMS_error')):
            ax.loglog([r['panels'] for r in selected],[r[key] for r in selected],'o-',label=method)
            ax.set(xlabel='Panels',ylabel=key);ax.grid(alpha=.3);ax.legend(fontsize=8)
    axes[1].axhline(data['Cp_RMS_limit'],linestyle='--',color='black')
    fig.tight_layout();fig.savefig(output/'coupled_errors.png',dpi=170);plt.close(fig)
    (output/'summary.json').write_text(json.dumps(summary,indent=2))
    with (output/'errors.csv').open('w',newline='') as f:
        keys=sorted(set().union(*(r.keys() for r in rows)))
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    table=''.join(f'<tr><td>{name}</td><td>{s["finest"]["velocity_vector_RMS_error"]:.6f}</td><td>{s["finest"]["Cp_RMS_error"]:.6f}</td><td>{s["Cp_validation_passed"]}</td></tr>' for name,s in summary.items())
    seamrows=''
    for row in seam['cases']:
        baseline=next(r for r in rows if r['method']==row['method'] and r['panels']==row['panels'])
        np.testing.assert_allclose(row['joined_Cp_RMS'],baseline['Cp_RMS_error'],rtol=1e-7,atol=1e-10)
        seamrows+=f'<tr><td>{row["method"]}</td><td>{row["panels"]}</td><td>{row["joined_Cp_RMS"]:.6f}</td><td>{row["split_Cp_RMS"]:.6f}</td><td>{row["seam_joined_Cp_RMS"]:.6f}</td><td>{row["seam_split_Cp_RMS"]:.6f}</td></tr>'
    (output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Validación conjunta en esfera</title><style>body{{font:17px system-ui;max-width:1200px;margin:30px auto;padding:15px}}td,th{{padding:12px;border-bottom:1px solid #ccc}}img{{width:100%}}</style>
<h1>Velocidad total y presión frente a solución analítica</h1><p>Esfera unitaria, velocidad incidente unitaria: U=1,5(eₓ−r̂ₓr̂), Cp=1−2,25 sin²θ. Los valores exactos se evalúan sobre las direcciones radiales de los centroides. Se resuelve una vez cada malla (80, 320, 1280 y 5120 paneles); las reconstrucciones comparten potencial y velocidad principal.</p>
<p>La validación de Cp conserva el límite anterior: RMS menor que 0,05 en la malla fina y descenso en cada refinamiento. El error vectorial de velocidad se muestra como diagnóstico adicional, sin inventar un umbral retrospectivo. El resultado LS reproduce la validación previa dentro de tolerancia 1e-7 relativa.</p>
<img src="coupled_errors.png" alt="Errores analíticos de velocidad y presión"><table><tr><th>Método</th><th>RMS velocidad fina</th><th>RMS Cp fino</th><th>Supera validación Cp</th></tr>{table}</table>
<h2>Control de la unión: mismos paneles, vecinos separados</h2><p>Se particionan los mismos triángulos de la esfera en dos grupos por el signo de la coordenada y de sus centroides. Se mantienen normales, potencial y velocidad principal, sin resolver de nuevo. Sólo cambia la conectividad disponible para reconstruir el gradiente. La franja de unión usa |r̂y| &lt; 0,15; no se excluye ninguna región de los errores globales.</p><table><tr><th>Método</th><th>Paneles</th><th>RMS global unido</th><th>RMS global separado</th><th>RMS franja unida</th><th>RMS franja separada</th></tr>{seamrows}</table><p>El control demuestra sensibilidad a vecinos ausentes en una superficie suave. No reproduce el pliegue geométrico de la raíz del ala ni su borde de salida. <a href="seam.toml">Datos del control de unión</a>.</p>
<p><strong>Una esfera cerrada y suave no valida los bordes abiertos del ala.</strong> No se modifican resultados de WingCAD ni se declara convergencia aerodinámica del ala a partir de este control. Las variantes experimentales siguen fuera del método de producción.</p>
<p><a href="errors.csv">Tabla completa</a> · <a href="audit.toml">Datos originales</a> · <a href="summary.json">Resumen numérico</a></p></html>''',encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
