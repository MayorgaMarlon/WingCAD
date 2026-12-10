"""Compare the same grouping experiment at two mesh resolutions."""
from pathlib import Path
import sys,tomllib,json,csv

output=Path(sys.argv[1]);output.mkdir(exist_ok=False)
rows=[]
for arg in sys.argv[2:]:
    folder=Path(arg);audit=tomllib.loads((folder/'grouped_equations.toml').read_text())
    assert audit['complete']
    for r in audit['cases']:rows.append(dict(triangles=audit['triangles'],**r))
assert len(rows)==6
with (output/'comparison.csv').open('w',newline='',encoding='utf-8') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
table=''.join(f"<tr><td>{r['triangles']}</td><td>{r['case']}</td><td>{r['CL']:.8g}</td><td>{r['CD']:.8g}</td><td>{r['triangle_normal_rms_mps']:.6g}</td><td>{r['pair_mean_normal_max_mps']:.6g}</td></tr>" for r in rows)
(output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Agrupación en dos resoluciones</title>
<style>body{{font:18px system-ui;max-width:1250px;margin:40px auto}}td,th{{padding:9px;border-bottom:1px solid #ddd;text-align:left}}</style>
<h1>Agrupación de incógnitas y colocación: dos resoluciones</h1>
<p>Dentro de cada resolución se conserva la misma malla conectada, estela, evaluación en centros triangulares, gradiente LS triangular,
promedio de Cp en pares de salida e integración de fuerzas. Cambian las restricciones de intensidades y las ecuaciones retenidas.</p>
<table><tr><th>Triángulos</th><th>Variante</th><th>CL</th><th>CD</th><th>Residuo individual RMS (m/s)</th><th>Máximo residuo medio por par (m/s)</th></tr>{table}</table>
<p>El caso triangular impone las ecuaciones en los centros donde se mide el residuo. El agrupado central las impone en otros puntos.
El agrupado promediado impone únicamente el promedio de cada par: los residuos individuales pueden cancelarse sin ser pequeños.</p>
<p>Los CL/CD de las variantes agrupadas aquí corresponden a una reconstrucción triangular común de diagnóstico;
no sustituyen los resultados agrupados de producción, que se evalúan en centros de paneles agrupados.
Dos resoluciones no demuestran convergencia. No se cambia el ejecutable.</p>
<a href="comparison.csv">CSV completo</a></html>''',encoding='utf-8')
print(json.dumps(rows,indent=2))
