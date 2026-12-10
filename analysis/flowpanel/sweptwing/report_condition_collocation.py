"""Conditioning and spatial residual diagnostics for the fixed Weber mesh."""
import csv
from pathlib import Path
import sys
import tomllib
import numpy as np


def main():
    folder = Path(sys.argv[1]).resolve()
    audit = tomllib.loads((folder / 'square_control.toml').read_text())
    if not audit['complete']:
        raise ValueError('Incomplete audit')
    rows, region_rows = [], []
    for record in audit['records']:
        name = record['name']
        values = np.loadtxt(folder / f'{name}_triangle_residuals.csv', delimiter=',')
        eta = np.abs(2 * values[:, 2] / 2.4892)
        xc = (values[:, 1] - np.abs(values[:, 2])) / .49784
        residual = values[:, 4]
        masks = {'leading_edge_xc_lt_005': xc < .05, 'trailing_edge_xc_gt_095': xc > .95,
                 'root_eta_lt_01': eta < .1, 'tip_eta_gt_09': eta > .9,
                 'interior': (xc >= .05) & (xc <= .95) & (eta >= .1) & (eta <= .9)}
        for region, mask in masks.items():
            r = residual[mask]
            region_rows.append([name, region, len(r), float(np.sqrt(np.mean(r*r))), float(np.max(np.abs(r)))])
        worst = np.argmax(np.abs(residual))
        rows.append(f"<tr><td>{name}</td><td>{record['condition_1norm']:.6g}</td>"
                    f"<td>{record['relative_backward_error']:.3g}</td>"
                    f"<td>{record['observed_amplification']:.5g}</td>"
                    f"<td>{int(values[worst,0])}</td><td>{xc[worst]:.5f}</td><td>{eta[worst]:.5f}</td></tr>")
    with (folder / 'regional_residuals.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['case', 'region', 'triangles', 'normal_rms_mps', 'normal_max_mps'])
        writer.writerows(region_rows)
    region_html = ''.join('<tr>' + ''.join(f'<td>{x:.6g}</td>' if isinstance(x, float) else f'<td>{x}</td>' for x in row) + '</tr>' for row in region_rows)
    (folder / 'condition_report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Condicionamiento y residuos</title><style>body{{font:17px system-ui;max-width:1250px;margin:40px auto}}
    td,th{{padding:9px;border-bottom:1px solid #ddd;text-align:left}}</style>
    <h1>Condicionamiento y localización de residuos</h1>
    <p>Misma malla, intensidades agrupadas y sistema cuadrado. Solo cambia la colocación.
    Condición en norma 1 de la matriz sin reescalado. Amplificación medida con una perturbación sinusoidal fija del lado derecho;
    no representa el peor caso ni una perturbación geométrica.</p>
    <table><tr><th>Caso</th><th>Condición κ₁</th><th>Error hacia atrás relativo</th><th>Amplificación observada</th>
    <th>Triángulo peor residuo</th><th>x/c</th><th>|2y/b|</th></tr>{''.join(rows)}</table>
    <h2>Residuo normal por región (m/s)</h2><p>Las bandas de cuerda y envergadura se solapan; no deben sumarse.</p>
    <table><tr><th>Caso</th><th>Región</th><th>Triángulos</th><th>RMS</th><th>Máximo</th></tr>{region_html}</table>
    <p>No es una validación de convergencia. Un error algebraico pequeño no garantiza que el campo cumpla la condición de contorno fuera de los puntos impuestos.</p>
    </html>''', encoding='utf-8')
    print(folder / 'condition_report.html')


if __name__ == '__main__':
    main()
