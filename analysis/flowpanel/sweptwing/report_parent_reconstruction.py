"""Report independently replayed reconstruction and manufactured-gradient checks."""
from pathlib import Path
import sys
import json
import tomllib
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    root, replay = map(Path, sys.argv[1:3])
    replay_audit = tomllib.loads((replay/'boundary_refinement.toml').read_text())
    assert replay_audit['complete']
    records = [json.loads((p/'audit.json').read_text()) for p in root.iterdir() if p.is_dir()]
    records.sort(key=lambda r:r['triangles'])
    assert len(records)==5
    checks = {r['case']:r for r in replay_audit['records']}
    for r in records:
        assert checks[r['case']]['principal_reconstruction_checked']
        assert checks[r['case']]['principal_reconstruction_sample_max_difference_mps']<1e-8
    fig, axes = plt.subplots(1,3,figsize=(15,4))
    for index,label in enumerate(['legacy','quadratic_candidate']):
        axes[0].loglog([r['triangles'] for r in records],
                      [r['smooth_linear_vector_rms' if index==0 else 'smooth_quadratic_vector_rms'] for r in records], 'o-',label=label)
        for ax,quantity in zip(axes[1:],['CL','CD']):
            ax.semilogx([r['triangles'] for r in records],[r['records'][index][quantity] for r in records], 'o-',label=label)
            ax.set_ylabel(quantity)
    axes[0].set_ylabel('Manufactured smooth-gradient RMS error')
    for ax in axes:
        ax.set_xlabel('Triangles');ax.grid(True,alpha=.3);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(root/'reconstruction.png',dpi=160);plt.close(fig)
    rows=''
    with (root/'summary.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.writer(stream);writer.writerow(['triangles','CL_legacy','CL_candidate','CD_legacy','CD_candidate','smooth_error_legacy','smooth_error_candidate'])
        for r in records:
            old,new=r['records']
            values=[r['triangles'],old['CL'],new['CL'],old['CD'],new['CD'],r['smooth_linear_vector_rms'],r['smooth_quadratic_vector_rms']]
            writer.writerow(values)
            rows+='<tr>'+''.join(f'<td>{v:.8g}</td>' for v in values)+'</tr>'
    max_replay=max(r['principal_reconstruction_sample_max_difference_mps'] for r in checks.values())
    (root/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Reconstrucción de velocidad y presión agrupada</title><style>body{{font:18px system-ui;max-width:1300px;margin:40px auto}}
    img{{max-width:100%}}td,th{{padding:8px;text-align:left;border-bottom:1px solid #ddd}}</style>
    <h1>Reconstrucción de velocidad superficial y Cp</h1>
    <p>Se reconstruye por separado el gradiente tangencial. La velocidad principal se recupera del resultado guardado restando
    el gradiente original reconstruido independientemente; se comprueba por evaluación directa de FLOWPanel en 1.024 centros por malla.
    Diferencia máxima en esos puntos: {max_replay:.5g} m/s.</p>
    <img src="reconstruction.png" alt="Errores de gradiente y coeficientes para ambas reconstrucciones">
    <table><tr><th>Triángulos</th><th>CL original</th><th>CL candidato</th><th>CD original</th><th>CD candidato</th>
    <th>Error suave original</th><th>Error suave candidato</th></tr>{rows}</table>
    <p>El candidato ajusta un polinomio cuadrático local con los mismos vecinos de dos anillos, sin cruzar la estela.
    Se verifica reproducción de pendientes conocidas en el plano tangente y se compara el gradiente de sin(x/c)cos(y/b)
    con su derivada tangencial exacta. Estas pruebas no demuestran exactitud para las intensidades aerodinámicas resueltas.</p>
    <p>La velocidad reconstruida se convierte mediante Cp=1−|V|²/U∞² y conserva el mismo ajuste por pares de salida.
    No se altera la malla, la solución de intensidades ni la estela. No se ha sustituido el método de producción ni se declara convergencia.</p>
    <p>CSV de velocidad, gradiente y Cp antes/después del ajuste en cada subcarpeta. <a href="summary.csv">Resumen CSV</a>.</p>
    </html>''',encoding='utf-8')
    print(json.dumps(dict(max_replay_difference_mps=max_replay, report=str(root/'report.html')),indent=2))


if __name__=='__main__':
    main()
