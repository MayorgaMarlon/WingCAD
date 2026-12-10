"""Audit saved root-connectivity replays without solving or changing fields."""
from pathlib import Path
import csv
import hashlib
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare import L, D, Q, B, C


def main():
    out = Path(sys.argv[1])
    out.mkdir(exist_ok=False)
    base = ROOT / 'exports/flowpanel/weber/root_connectivity_control'
    rows, peaks, hashes = [], [], {}
    for route in ('cad', 'official'):
        for level in ('coarse', 'medium', 'fine'):
            folder = base / f'{route}_{level}'
            def remember(path):
                hashes[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
                return path
            principal = np.loadtxt(remember(folder/'principal.csv'), delimiter=',')
            groups = np.loadtxt(remember(folder/'groups.csv'), delimiter=',', dtype=int)-1
            geometries = []
            for variant in ('disconnected', 'welded'):
                nodes, cells, fields = load_fields(remember(folder/variant/'wing.vtk'))
                tri = nodes[cells]
                geometries.append(tri)
                centers = tri.mean(axis=1)
                av = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0])/2
                grad = fields['Ugradmu']
                velocity = principal+grad
                # Exact Bernoulli decomposition, not independent physical terms.
                p = 1-np.sum(principal**2, axis=1)/900
                g = -np.sum(grad**2, axis=1)/900
                cross = -2*np.sum(principal*grad, axis=1)/900
                raw = 1-np.sum(velocity**2, axis=1)/900
                np.testing.assert_allclose(p+g+cross, raw, atol=1e-12, rtol=0)
                corrected = raw.copy()
                for group in groups:
                    corrected[group] = corrected[group].mean()
                np.testing.assert_allclose(corrected, fields['Cp'], atol=1e-8, rtol=0)
                force_raw = -Q*raw[:,None]*av
                force = -Q*corrected[:,None]*av
                np.testing.assert_allclose(force, fields['F'], atol=1e-8, rtol=0)
                te = np.zeros(len(cells), dtype=bool)
                te[groups.ravel()] = True
                eta = 2*np.abs(centers[:,1])/B
                xc = (centers[:,0]-abs(centers[:,1]))/C
                masks = {'root_TE': (eta<.1)&te,
                         'root_other': (eta<.1)&~te,
                         'other': eta>=.1}
                for region, mask in masks.items():
                    rows.append(dict(route=route, level=level, variant=variant, region=region,
                        panels=int(mask.sum()), Cp_raw_min=float(raw[mask].min()),
                        Cp_min=float(corrected[mask].min()),
                        speed_max=float(np.linalg.norm(velocity[mask],axis=1).max()),
                        CD_raw=float(force_raw[mask].sum(axis=0)@D/(Q*B*C)),
                        CD=float(force[mask].sum(axis=0)@D/(Q*B*C)),
                        CL=float(force[mask].sum(axis=0)@L/(Q*B*C))))
                for idx in np.argsort(raw)[:8]:
                    peaks.append(dict(route=route,level=level,variant=variant,cell_zero_based=int(idx),
                        x_over_c=float(xc[idx]),eta=float(eta[idx]),TE_group=bool(te[idx]),
                        principal_speed=float(np.linalg.norm(principal[idx])),
                        gradient_speed=float(np.linalg.norm(grad[idx])),surface_speed=float(np.linalg.norm(velocity[idx])),
                        Cp_principal=float(p[idx]),Cp_gradient_square=float(g[idx]),Cp_cross=float(cross[idx]),
                        Cp_raw=float(raw[idx]),Cp_corrected=float(corrected[idx])))
            np.testing.assert_allclose(*geometries, atol=1e-10, rtol=0)
    for name, data in [('regions.csv', rows), ('peak_decomposition.csv', peaks)]:
        with (out/name).open('w', newline='', encoding='utf-8') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(data[0]))
            writer.writeheader();writer.writerows(data)
    (out/'audit.json').write_text(json.dumps(dict(inputs_sha256=hashes,
        checks='12 saved reconstructions: Bernoulli, four-cell TE correction, forces; identical geometry per pair.',
        limitations='Saved fields replay only. No new aerodynamic solve. Principal velocity is held fixed. Root is a crease. No proof that welding is the correct surface limit.'),indent=2))
    table=''.join(f"<tr><td>{r['route']} {r['level']}</td><td>{r['variant']}</td><td>{r['Cp_raw_min']:.6g}</td><td>{r['Cp_min']:.6g}</td><td>{r['speed_max']:.6g}</td><td>{r['CD_raw']:.7g}</td><td>{r['CD']:.7g}</td></tr>" for r in rows if r['region']=='root_TE')
    (out/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Root trailing-edge pressure audit</title>
    <style>body{font:17px system-ui;max-width:1250px;margin:40px auto}td,th{padding:9px;border-bottom:1px solid #ddd}</style>
    <h1>Auditoría de presión: raíz y borde de salida</h1>
    <p>Revisión de resultados guardados, sin modificar la solución ni eliminar paneles. Región raíz: |2y/b| &lt; 0,1;
    borde de salida: grupos reales de cuatro triángulos de la corrección nativa.</p>
    <table><tr><th>Caso</th><th>Conectividad</th><th>Cp bruto mínimo</th><th>Cp corregido mínimo</th><th>Velocidad máx. m/s</th><th>CD regional bruto</th><th>CD regional corregido</th></tr>'''+table+'''</table>
    <p>La identidad de Bernoulli, la corrección por grupos y las fuerzas se verifican para los 12 campos.
    Las velocidades principales y las intensidades se mantienen fijas en este experimento previo; cambia la reconstrucción por conectividad.
    Los términos cuadrático y cruzado del CSV son una descomposición algebraica, no contribuciones físicas independientes.</p>
    <p>Eliminar el pico mediante conectividad no valida el tratamiento de la arista central ni demuestra convergencia interior.
    La comparación local anterior excluye η &lt; 0,05 y x/c &gt; 0,99: debe investigarse por separado.</p>
    <a href="regions.csv">Integrales regionales</a> · <a href="peak_decomposition.csv">Velocidades y Cp por panel extremo</a> · <a href="audit.json">Procedencia y verificaciones</a>''',encoding='utf-8')
    print(json.dumps([p for p in peaks if p['level']=='fine'][::8],indent=2))


if __name__=='__main__':
    main()
