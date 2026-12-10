"""Render the square collocation diagnostic without a graphical application."""
from pathlib import Path
import sys
import tomllib


def main():
    folder = Path(sys.argv[1]).resolve()
    audit = tomllib.loads((folder / 'square_control.toml').read_text())
    if not audit['complete']:
        raise ValueError('Incomplete control; no final report generated')
    labels = {'center': 'Centro del panel agrupado', 'toward_first': 'Mitad hacia triángulo 1',
              'first_triangle': 'Centro del triángulo 1', 'toward_second': 'Mitad hacia triángulo 2',
              'second_triangle': 'Centro del triángulo 2'}
    rows = ''
    for r in audit['records']:
        far = next(d for d in r['distances'] if d['distance_over_chord'] == .1)
        rows += (f"<tr><td>{labels[r['name']]}</td><td>{r['own_residual_max_mps']:.5g}</td>"
                 f"<td>{r['triangle_residual_rms_mps']:.5g}</td>"
                 f"<td>{r['center_residual_rms_mps']:.5g}</td><td>{far['rms_components_mps']:.5g}</td></tr>")
    (folder / 'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Control cuadrado de colocación</title><style>body{{font:18px system-ui;max-width:1200px;margin:40px auto}}
    td,th{{padding:10px;text-align:left;border-bottom:1px solid #ddd}}</style>
    <h1>Una ecuación por intensidad agrupada</h1>
    <p>{audit['triangles']} triángulos, {audit['unknowns']} incógnitas y ecuaciones en cada prueba.
    Misma geometría, normales, estela, núcleo y solución LU completa. Solo varían los puntos de colocación.</p>
    <table><tr><th>Puntos</th><th>Residuo propio máximo</th><th>Residuo RMS en todos los centros triangulares</th>
    <th>Residuo RMS en centros agrupados</th><th>Diferencia RMS de velocidad a 0,1 cuerdas respecto al caso central</th></tr>{rows}</table>
    <p>Todos los valores de la tabla están en m/s. El residuo propio mide las ecuaciones impuestas;
    los otros residuos comprueban puntos no necesariamente impuestos.</p>
    <p>El caso central se verifica contra la solución previa con simetría. No se reconstruye presión ni se recalculan CL/CD.
    Esta prueba de sensibilidad en una sola malla no establece convergencia ni selecciona por sí sola el método correcto.</p>
    <p>Datos detallados: <a href="square_control.toml">square_control.toml</a>. Intensidades y puntos de cada variante conservados en CSV.</p>
    </html>''', encoding='utf-8')
    print(folder / 'report.html')


if __name__ == '__main__':
    main()
