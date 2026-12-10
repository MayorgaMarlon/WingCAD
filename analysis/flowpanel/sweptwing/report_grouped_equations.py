"""Common postprocessing comparison for the grouped-equation diagnostic."""
from pathlib import Path
import sys,tomllib,json

folder=Path(sys.argv[1]);audit=tomllib.loads((folder/'grouped_equations.toml').read_text())
assert audit['complete']
rows=audit['cases']
table=''.join(f"<tr><td>{r['case']}</td><td>{r['unknowns']}</td><td>{r['CL']:.9g}</td><td>{r['CD']:.9g}</td><td>{r['triangle_normal_rms_mps']:.6g}</td><td>{r['pair_mean_normal_max_mps']:.6g}</td></tr>" for r in rows)
(folder/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Incógnitas agrupadas y colocación</title>
<style>body{{font:18px system-ui;max-width:1250px;margin:40px auto}}td,th{{padding:10px;border-bottom:1px solid #ddd;text-align:left}}</style>
<h1>Agrupación y ecuaciones con reconstrucción común</h1>
<p>{audit['triangles']} triángulos idénticos, raíz conectada, misma estela y condiciones. Se evalúa la velocidad en los centros triangulares
y se usa el mismo gradiente LS triangular, Cp por Bernoulli, ajuste de pares de salida e integración de fuerzas en las tres variantes.</p>
<table><tr><th>Caso</th><th>Incógnitas</th><th>CL</th><th>CD</th><th>Residuo normal RMS en triángulos (m/s)</th><th>Máximo promedio por par (m/s)</th></tr>{table}</table>
<p>triangular: una intensidad y una ecuación por triángulo. grouped_center: una intensidad por par, ecuación en su centro.
grouped_average_equations: una intensidad por par, promedio de las dos ecuaciones triangulares (sistema cuadrado, no mínimos cuadrados).</p>
<p>Agrupar modifica necesariamente el espacio de incógnitas y las ecuaciones retenidas. El promedio puede cancelar residuos opuestos;
por ello se muestran también los residuos individuales. La reconstrucción común es un instrumento diagnóstico, no el posproceso de producción agrupado.</p>
<p>Una sola resolución no demuestra convergencia. No se cambia el ejecutable. Datos completos en <a href="grouped_equations.toml">auditoría</a> y carpetas CSV.</p></html>''',encoding='utf-8')
print(json.dumps(rows,indent=2));print(folder/'report.html')
