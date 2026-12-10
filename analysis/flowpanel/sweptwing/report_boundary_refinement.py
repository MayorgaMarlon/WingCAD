"""Report sampled boundary residuals across saved parent-panel mesh levels."""
from pathlib import Path
import sys
import tomllib
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    folder = Path(sys.argv[1]).resolve()
    audit = tomllib.loads((folder / 'boundary_refinement.toml').read_text())
    if not audit['complete']:
        raise ValueError('Incomplete audit')
    records = sorted(audit['records'], key=lambda r: r['triangles'])
    regions = ['all', 'interior', 'leading_edge', 'trailing_edge', 'root', 'tip']
    fig, ax = plt.subplots(figsize=(9, 5))
    for region in regions:
        ax.plot([r['triangles'] for r in records],
                [r['regions'][region]['area_weighted_rms_mps'] for r in records], 'o-', label=region)
    ax.set(xscale='log', xlabel='Triangles', ylabel='Sampled area-weighted normal residual RMS (m/s)')
    ax.grid(True, alpha=.3)
    ax.legend(ncol=3)
    fig.tight_layout()
    fig.savefig(folder / 'boundary_residuals.png', dpi=160)
    plt.close(fig)
    table = ''
    with (folder / 'summary.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['triangles', 'region', 'count', 'rms_mps', 'area_weighted_rms_mps', 'sample_max_mps'])
        for r in records:
            table += f"<tr><td>{r['triangles']}</td>"
            for region in regions:
                stats = r['regions'][region]
                table += f"<td>{stats['area_weighted_rms_mps']:.6g}</td>"
                writer.writerow([r['triangles'], region, stats['count'], stats['rms_mps'], stats['area_weighted_rms_mps'], stats['max_mps']])
            table += '</tr>'
    headings = ''.join(f'<th>{region}</th>' for region in regions)
    (folder / 'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Residuos independientes al refinar</title><style>body{{font:18px system-ui;max-width:1200px;margin:40px auto}}
    td,th{{padding:9px;text-align:left;border-bottom:1px solid #ddd}}img{{max-width:100%}}</style>
    <h1>Condición de no penetración al refinar la malla</h1>
    <p>Soluciones guardadas con el mismo método de paneles agrupados y colocación central.
    Verificación del campo en ambos centros triangulares de 1.024 pares seleccionados aleatoriamente con semilla fija por malla.</p>
    <img src="boundary_residuals.png" alt="Residuos de velocidad normal frente al número de triángulos">
    <p>RMS ponderado por área, estimado sobre la muestra, en m/s:</p>
    <table><tr><th>Triángulos</th>{headings}</tr>{table}</table>
    <p>Los puntos siguen cada malla: no son posiciones físicas idénticas entre resoluciones. Los máximos son muestrales.
    Las regiones de cuerda y envergadura se solapan. Se verifica la reproducción del residuo en los centros originales antes de evaluar los puntos adicionales.</p>
    <p>Este control no recalcula CL/CD ni declara convergencia a partir de los coeficientes integrados.</p>
    <p><a href="summary.csv">Datos CSV</a> · <a href="boundary_refinement.toml">Auditoría completa</a></p></html>''', encoding='utf-8')
    print(folder / 'report.html')


if __name__ == '__main__':
    main()
