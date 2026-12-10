"""Report the independently solved split/welded-root control."""
from pathlib import Path
import sys,tomllib,csv,json
import numpy as np

folder=Path(sys.argv[1]);audit=tomllib.loads((folder/'audit.toml').read_text())
assert audit['complete']
rows=audit['cases']
recovered={}
for r in rows:
    path=folder/r['case']/r['variant']
    captured=np.loadtxt(path/'principal.csv',delimiter=',')
    gradient=np.loadtxt(path/'gradient.csv',delimiter=',')
    cp=np.loadtxt(path/'Cp.csv',delimiter=',')
    # Old diagnostic captures used views mutated by addfields. Distinguish them
    # using Bernoulli away from the TE correction (90th percentile excludes it).
    error_total=float(np.quantile(abs(cp-(1-np.sum(captured**2,axis=1)/900)),.9))
    error_principal=float(np.quantile(abs(cp-(1-np.sum((captured+gradient)**2,axis=1)/900)),.9))
    assert min(error_total,error_principal)<1e-10
    mutated=error_total<error_principal
    principal=captured-gradient if mutated else captured
    recovered[r['case'],r['variant']]=principal
    r['capture_was_total_velocity']=mutated
    np.savetxt(path/'principal_verified.csv',principal,delimiter=',')
for r in rows:
    if r['variant']=='welded':
        r['principal_max_difference_mps']=float(np.max(abs(recovered[r['case'],'welded']-recovered[r['case'],'disconnected'])))
        r['linear_field_identity_passed']=r['principal_max_difference_mps']<1e-7 and r['gamma_max_difference']<1e-7
        assert r['linear_field_identity_passed']
(folder/'verified_audit.json').write_text(json.dumps(audit,indent=2))
with (folder/'coefficients.csv').open('w',newline='',encoding='utf-8') as stream:
    writer=csv.writer(stream);writer.writerow(['case','variant','triangles','CL','CD'])
    for r in rows:writer.writerow([r[k] for k in ['case','variant','triangles','CL','CD']])
table=''.join(f"<tr><td>{r['triangles']}</td><td>{r['variant']}</td><td>{r['CL']:.10g}</td><td>{r['CD']:.10g}</td></tr>" for r in rows)
checks=''.join(f"<tr><td>{r['triangles']}</td><td>{r['gamma_max_difference']:.4g}</td><td>{r['principal_max_difference_mps']:.4g}</td><td>{r['gradient_max_difference_mps']:.5g}</td><td>{r['root_delta_CD']:.6g}</td><td>{r['outside_root_delta_CD']:.6g}</td></tr>" for r in rows if r['variant']=='welded')
(folder/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Raíz dividida y conectada</title>
<style>body{{font:18px system-ui;max-width:1250px;margin:40px auto}}td,th{{padding:10px;border-bottom:1px solid #ddd;text-align:left}}</style>
<h1>Efecto aislado de conectar la raíz</h1>
<p>Mismas coordenadas de cada triángulo, normales, puntos de control, estela y una incógnita por triángulo.
Se resuelven ambos sistemas completos. Solo cambian las identidades compartidas de los vértices de raíz.
Las dos semialas permanecen acopladas aerodinámicamente incluso en el caso dividido.</p>
<table><tr><th>Triángulos</th><th>Raíz</th><th>CL</th><th>CD</th></tr>{table}</table>
<h2>Diferencias al conectar</h2><table><tr><th>Triángulos</th><th>Máx. Δintensidad</th><th>Máx. Δvelocidad principal (m/s)</th>
<th>Máx. Δgradiente (m/s)</th><th>ΔCD raíz</th><th>ΔCD fuera raíz</th></tr>{checks}</table>
<p>Reconstrucción LS de dos anillos y mismo promedio de Cp en pares de salida. Conectar la raíz permite vecinos del lado opuesto en el gradiente.
Raíz: |2y/b| &lt; 0,1. La comparación no cambia las incógnitas a paneles agrupados y no demuestra convergencia.</p>
<p>El registro inicial capturó la velocidad después de añadir el gradiente por compartir memoria con el campo modificado.
La auditoría verificada separa el gradiente y comprueba la identificación mediante Bernoulli fuera del ajuste de salida.
Los archivos principal_verified.csv contienen la velocidad principal; los originales se conservan para trazabilidad.</p>
<p><a href="coefficients.csv">Coeficientes CSV</a> · <a href="verified_audit.json">Auditoría verificada</a>. Campos por variante en sus subcarpetas.</p></html>''',encoding='utf-8')
print(folder/'report.html')
