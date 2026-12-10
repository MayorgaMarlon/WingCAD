"""Run the production candidate reconstruction on a prescribed analytic field."""
from pathlib import Path
import csv
import json
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reconstruct_parent_surface import reconstruct


def main():
    base, output = map(Path, sys.argv[1:3])
    output.mkdir(exist_ok=False)
    rows = []
    for name in sys.argv[3:]:
        target = output/name
        target.mkdir()
        reconstruct(base/name, target)
        audit = json.loads((target/'prescribed_field.json').read_text())
        for record in audit['records']:
            rows.append(dict(case=name, triangles=audit['triangles'], **record))
    with (output/'errors.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for method in ('linear', 'quadratic'):
        data = [r for r in rows if r['method'] == method]
        axes[0].loglog([r['triangles'] for r in data], [r['Cp_area_RMS'] for r in data], 'o-', label=method)
        axes[1].loglog([r['triangles'] for r in data], [abs(r['CD_error']) for r in data], 'o-', label=method)
    for ax, title in zip(axes, ('Area-weighted Cp RMS error', 'Absolute discrete CD error')):
        ax.set(xlabel='Triangles', ylabel=title)
        ax.grid(alpha=.3)
        ax.legend()
    fig.tight_layout()
    fig.savefig(output/'errors.png', dpi=160)
    plt.close(fig)
    table = ''.join(f"<tr><td>{r['case']}</td><td>{r['method']}</td><td>{r['Cp_area_RMS']:.7g}</td><td>{r['CD_error']:.7g}</td></tr>" for r in rows)
    (output/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Control analítico de presión</title>
    <style>body{font:18px system-ui;max-width:1100px;margin:35px auto}td,th{padding:10px}img{max-width:100%}</style>
    <h1>Reconstrucción agrupada: campo prescrito conocido</h1>
    <p>Se utiliza el mismo ajuste lineal y cuadrático del candidato, sobre las mallas reales del ala.
    La intensidad prescrita es U c sin(x/c) cos(y/b). Su gradiente tangencial analítico determina la velocidad de referencia y Cp por Bernoulli.
    La velocidad principal prescrita es la proyección tangencial de la corriente libre.</p>
    <p>Esta prueba aísla reconstrucción, presión e integración discreta. NO resuelve el problema aerodinámico,
    NO valida la estela, ni representa el CD físico del ala. La referencia usa los mismos centros, normales
    y cuadratura discreta. No se aplica promedio de borde de salida a ninguno de los campos.</p>
    <img src="errors.png"><table><tr><th>Malla</th><th>Método</th><th>Error RMS Cp</th><th>Error CD discreto</th></tr>'''+table+'</table>', encoding='utf-8')
    print(json.dumps(rows, indent=2))


if __name__ == '__main__':
    main()
