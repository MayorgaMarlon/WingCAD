"""Render the fixed-solution reconstruction control."""
from pathlib import Path
import sys,tomllib

folder=Path(sys.argv[1])
audit=tomllib.loads((folder/'reconstruction_control.toml').read_text())
assert audit['complete']
rows=''.join(f"<tr><td>{r['case']}</td><td>{r['CL']:.10g}</td><td>{r['CD']:.10g}</td><td>{r['Cp_min']:.6g}</td></tr>" for r in audit['cases'])
(folder/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
<title>Reconstrucción con solución fija</title><style>body{{font:18px system-ui;max-width:1100px;margin:40px auto}}td,th{{padding:10px;border-bottom:1px solid #ddd;text-align:left}}</style>
<h1>Misma malla CAD, mismas intensidades: efecto de reconstrucción</h1>
<p>{audit['panels']} triángulos. Se mantienen nodos, conectividad, raíz dividida, estela, puntos de control y solución.
Native/LS cambia el gradiente; raw/paired cambia únicamente el promedio de Cp en los dos paneles de salida.
Native_saved conserva las correcciones originales de presión y fuerzas de FLOWPanel.</p>
<table><tr><th>Variante</th><th>CL</th><th>CD</th><th>Cp mínimo</th></tr>{rows}</table>
<p>Las fuerzas raw/paired se integran con áreas y normales exteriores idénticas.
El control no compara aún incógnitas agrupadas ni raíz conectada; una sola resolución no establece convergencia.
Se conservan CSV de velocidad, presión y fuerzas de cada variante. No se modifica el ejecutable.</p></html>''',encoding='utf-8')
print(folder/'report.html')
