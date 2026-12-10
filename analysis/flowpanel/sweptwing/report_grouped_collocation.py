"""Report a diagnostic bridge, without labelling least squares as exact enforcement."""
from pathlib import Path
import sys
import tomllib


def main():
    folder = Path(sys.argv[1]).resolve()
    audit = tomllib.loads((folder / 'collocation_control.toml').read_text())
    rows = ''.join(
        f"<tr><td>{r['distance_over_chord']:g}</td>"
        f"<td>{r['grouped_triangle_vs_parent_rms_mps']:.6g}</td>"
        f"<td>{r['grouped_triangle_vs_triangular_rms_mps']:.6g}</td>"
        f"<td>{r['parent_vs_triangular_rms_mps']:.6g}</td></tr>" for r in audit['records'])
    (folder / 'collocation_report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Control de puntos de colocación</title><style>body{{font:18px system-ui;max-width:1100px;margin:40px auto}}
    td,th{{padding:10px;text-align:left;border-bottom:1px solid #ddd}}</style>
    <h1>Intensidades agrupadas en puntos triangulares</h1>
    <p>Misma malla: {audit['triangles']} triángulos, {audit['grouped_unknowns']} incógnitas agrupadas.
    Método puente: una intensidad por par, condiciones en todos los centros triangulares, mínimos cuadrados sin ponderar.</p>
    <p>Residuo normal máximo: {audit['normal_residual_max_mps']:.8g} m/s;
    RMS: {audit['normal_residual_rms_mps']:.8g} m/s.
    Estacionariedad normalizada: {audit['normalized_stationarity']:.3g}.</p>
    <table><tr><th>Distancia/cuerda</th><th>Puente vs agrupado</th><th>Puente vs triangular</th>
    <th>Agrupado vs triangular</th></tr>{rows}</table>
    <p>Valores RMS de componentes de velocidad en m/s, evaluados en 512 puntos físicos idénticos.
    El puente cambia también la imposición exacta por minimización de residuos: no separa exclusivamente la posición de los puntos.
    No se adopta como corrección del solver, no establece convergencia y no recalcula CL/CD.</p></html>''', encoding='utf-8')
    print(folder / 'collocation_report.html')


if __name__ == '__main__':
    main()
