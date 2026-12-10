"""Render the staged identity audit without importing Qt or VTK."""
import html
import pathlib
import sys
import tomllib


def main():
    folder = pathlib.Path(sys.argv[1]).resolve()
    audit = tomllib.loads((folder / "stage_identity.toml").read_text())
    coefficients = tomllib.loads((folder / "identity.toml").read_text())
    rows = "".join(
        f"<tr><td>{html.escape(name)}</td><td>{row['maximum_absolute_difference']:.12g}</td>"
        f"<td>{row['tolerance']:.1e}</td><td>{'PASS' if row['passed'] else 'FAIL'}</td></tr>"
        for name, row in sorted(audit['checks'].items())
    )
    document = f"""<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Identidad por etapas</title><style>body{{font:18px system-ui;max-width:1100px;margin:40px auto}}
    table{{border-collapse:collapse;width:100%}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}</style>
    <h1>FLOWPanel nativo / adaptador WingCAD</h1>
    <p>Misma malla oficial: {audit['panels']} triángulos. Resultado: {'PASS' if audit['passed'] else 'FAIL'}.</p>
    <p>CL nativo: {coefficients['official_CL']:.12g}; adaptador: {coefficients['adapter_CL']:.12g}.<br>
    CD nativo: {coefficients['official_CD']:.12g}; adaptador: {coefficients['adapter_CD']:.12g}.</p>
    <p>Este control verifica la transferencia con la reconstrucción legacy_flowpanel.
    No demuestra convergencia ni valida el método experimental de paneles agrupados.
    Ambos recorridos usan el núcleo de FLOWPanel; no son dos solvers independientes.</p>
    <table><tr><th>Comprobación</th><th>Diferencia absoluta máxima</th><th>Tolerancia</th><th>Estado</th></tr>{rows}</table>
    <p>Datos de ambas rutas conservados en CSV junto al informe.</p></html>"""
    (folder / "report.html").write_text(document, encoding="utf-8")
    print(folder / "report.html")


if __name__ == "__main__":
    main()
