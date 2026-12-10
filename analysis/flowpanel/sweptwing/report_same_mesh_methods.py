"""Headless report for the controlled same-surface method comparison."""
import html
from pathlib import Path
import sys
import tomllib


def main():
    folder = Path(sys.argv[1]).resolve()
    data = tomllib.loads((folder / "comparison.toml").read_text())
    rows = "".join(
        f"<tr><td>{html.escape(k)}</td><td>{v['max_abs']:.8g}</td>"
        f"<td>{v['rms_components']:.8g}</td></tr>"
        for k, v in data['metrics'].items()
    )
    document = f"""<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Misma malla, dos tratamientos</title>
    <style>body{{font:18px system-ui;max-width:1100px;margin:40px auto}}table{{border-collapse:collapse;width:100%}}
    td,th{{padding:10px;text-align:left;border-bottom:1px solid #ddd}}</style>
    <h1>WingCAD: misma superficie, dos tratamientos</h1>
    <p>{data['triangles']} triángulos; 30 m/s; 4,2°; 1,225 kg/m³.
    Coordenadas, conectividad, normales y estela coinciden.</p>
    <table><tr><th>Método</th><th>CL</th><th>CD inviscidio</th></tr>
    <tr><td>Triangular, gradiente LS</td><td>{data['triangular_CL']:.10g}</td><td>{data['triangular_CD']:.10g}</td></tr>
    <tr><td>Paneles agrupados, gradiente LS</td><td>{data['parent_CL']:.10g}</td><td>{data['parent_CD']:.10g}</td></tr></table>
    <h2>Diferencias absolutas</h2><table><tr><th>Campo</th><th>Máximo</th><th>RMS de componentes</th></tr>{rows}</table>
    <p>Las velocidades inducidas se evalúan en puntos físicos idénticos para ambos métodos.
    Los campos de gradiente y Cp son representaciones por celda: sus diferencias también incluyen
    distintos puntos de reconstrucción. Las fuerzas del panel agrupado se reparten por área sobre sus triángulos.</p>
    <p>Esta prueba cambia deliberadamente las incógnitas y la colocación de las ecuaciones.
    No demuestra que un método sea correcto ni establece convergencia. No es una comparación con los coeficientes tabulados del tutorial.</p>
    </html>"""
    (folder / "report.html").write_text(document, encoding="utf-8")
    print(folder / "report.html")


if __name__ == '__main__':
    main()
