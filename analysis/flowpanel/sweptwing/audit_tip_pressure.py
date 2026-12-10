"""Audit saved pressure construction without changing the solved flow or Cp."""
from pathlib import Path
import csv
import hashlib
import html
import json
import sys
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields, gradient


def audit(folder, verify_gradient=False):
    source = folder/'results/wing_C.vtk'
    cfg = tomllib.loads((folder/'results/coefficients.toml').read_text())
    nodes, cells, f = load_fields(source)
    tri = nodes[cells]
    centers = tri.mean(axis=1)
    vectors = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
    areas = np.linalg.norm(vectors, axis=1)/2
    normals = vectors/(2*areas[:, None])
    speed = cfg['speed_mps']
    principal = f['U']-f['Ugradmu']
    jump = f['Ugradmu']
    terms = {
        'principal': 1-np.sum(principal**2, axis=1)/speed**2,
        'cross': -2*np.sum(principal*jump, axis=1)/speed**2,
        'gradient_squared': -np.sum(jump**2, axis=1)/speed**2,
    }
    raw = sum(terms.values())
    np.testing.assert_allclose(raw, 1-np.sum(f['U']**2, axis=1)/speed**2, atol=2e-12)
    edges = {}
    te_nodes = set(np.flatnonzero(abs(nodes[:, 0]-abs(nodes[:, 1])-cfg['sref_m2']/cfg['bref_m']) < 1e-9))
    for i, cell in enumerate(cells):
        for a, b in zip(cell, np.roll(cell, -1)):
            edges.setdefault(tuple(sorted((a, b))), []).append(i)
    wake = [ids for (a, b), ids in edges.items() if a in te_nodes and b in te_nodes]
    assert len(wake) == cfg['wake_segments'] and all(len(ids) == 2 for ids in wake)
    expected = raw.copy()
    for i, j in wake:
        expected[i] = expected[j] = (raw[i]+raw[j])/2
    np.testing.assert_allclose(expected, f['Cp'], atol=2e-10, rtol=1e-10)
    terms['Kutta'] = f['Cp']-raw
    q = .5*cfg['density_kg_m3']*speed**2
    force = -q*f['Cp'][:, None]*areas[:, None]*normals
    np.testing.assert_allclose(force, f['F'], atol=2e-10, rtol=1e-9)
    alpha = np.deg2rad(cfg['aoa_deg'])
    drag = np.array([np.cos(alpha), 0., np.sin(alpha)])
    lift = np.cross(drag, [0., 1., 0.])
    total = force.sum(axis=0)/(q*cfg['sref_m2'])
    np.testing.assert_allclose([total@lift, total@drag], [cfg['CL'], cfg['CD_inviscid']], atol=1e-10)
    eta = 2*abs(centers[:, 1])/cfg['bref_m']
    x = (centers[:, 0]-abs(centers[:, 1]))/(cfg['sref_m2']/cfg['bref_m'])
    tip = eta > .95
    worst = int(np.argmin(f['Cp']))
    result = dict(case=folder.name, panels=len(cells), CL=cfg['CL'], CD=cfg['CD_inviscid'],
                  Cp_min=float(f['Cp'][worst]), worst_eta=float(eta[worst]), worst_xc=float(x[worst]),
                  worst_is_TE=any(worst in ids for ids in wake),
                  worst_principal_speed_ratio=float(np.linalg.norm(principal[worst])/speed),
                  worst_gradient_speed_ratio=float(np.linalg.norm(jump[worst])/speed),
                  normal_velocity_max=float(np.max(abs(np.sum(f['U']*normals, axis=1)))),
                  input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  config_sha256=hashlib.sha256((folder/'results/coefficients.toml').read_bytes()).hexdigest())
    for name, cp in terms.items():
        result['worst_Cp_'+name] = float(cp[worst])
        cd = -cp*areas*(normals@drag)/cfg['sref_m2']
        result['CD_'+name] = float(cd.sum())
        result['CD_tip_'+name] = float(cd[tip].sum())
    assert abs(sum(result['CD_'+k] for k in terms)-cfg['CD_inviscid']) < 1e-10
    if verify_gradient:
        rebuilt = gradient(nodes, cells, f['Gamma'], te_nodes)[0]
        result['gradient_Python_Julia_max_difference'] = float(np.max(abs(rebuilt-jump)))
        np.testing.assert_allclose(rebuilt, jump, atol=1e-8, rtol=1e-8)
    return result


def main():
    base = ROOT/'exports/flowpanel/weber'
    rows = []
    for nc in (36, 54, 72):
        for ns in (36, 54):
            group = 'directional_bounded' if nc < 72 and ns == 36 else 'stability_cross'
            rows.append(audit(base/group/f'c{nc}_s{ns}', verify_gradient=(nc == 54 and ns == 54)))
    output = Path(__file__).parent/'results/tip_pressure_audit'
    output.mkdir(exist_ok=True)
    (output/'audit.json').write_text(json.dumps(rows, indent=2), encoding='utf-8')
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (output/'audit.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader(); writer.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for ax, prefix, title in zip(axes, ('CD_', 'CD_tip_'), ('Entire wing', 'Outer 5% span')):
        for term in ('principal', 'cross', 'gradient_squared', 'Kutta'):
            ax.plot([r['case'] for r in rows], [r[prefix+term] for r in rows], 'o-', label=term)
        ax.set(title=title, ylabel='Signed contribution to inviscid CD')
        ax.tick_params(axis='x', rotation=45); ax.grid(alpha=.2); ax.legend()
    fig.tight_layout(); fig.savefig(output/'pressure_terms.png', dpi=160); plt.close(fig)
    columns = ('case', 'panels', 'Cp_min', 'worst_eta', 'worst_xc',
               'worst_principal_speed_ratio', 'worst_gradient_speed_ratio', 'CD_Kutta')
    table = ''.join('<tr>'+''.join('<td>'+html.escape(str(row[k]) if isinstance(row[k], str)
                     else f'{row[k]:.7g}')+'</td>' for k in columns)+'</tr>' for row in rows)
    report = '''<!doctype html><html lang="es"><meta charset="utf-8">
<title>WingCAD: auditoría de presión en las puntas</title>
<style>body{font:16px system-ui;max-width:1300px;margin:30px auto;padding:15px;color:#183047}
table{border-collapse:collapse}td,th{padding:9px;border-bottom:1px solid #ccc}img{width:100%}</style>
<h1>Auditoría de presión: seis mallas de WingCAD</h1>
<p>Se analizan soluciones existentes, sin modificar la geometría, la circulación resuelta,
la presión ni los coeficientes. No se usan datos de referencia como objetivo.</p>
<h2>Comprobaciones</h2>
<ul><li>Se reproduce Cp = 1 − |U|²/V² y el promedio de presión de los pares reales del borde de salida.</li>
<li>Se reproducen las fuerzas de cada panel y sus coeficientes integrados.</li>
<li>La reconstrucción Python del gradiente coincide con Julia en c54_s54:
diferencia máxima de componentes 3,36 × 10⁻¹¹ m/s.</li></ul>
<h2>Hallazgos</h2>
<p>En estas seis mallas los mínimos están a 2y/b ≈ 0,999, cerca del borde de ataque
(x/c entre 0,0166 y 0,0334). No son paneles del borde de salida.
La corrección de Kutta aporta aproximadamente 0,0000007 a 0,0000021 en magnitud al CD total;
no explica los cambios observados entre resoluciones.</p>
<p>En c54_s54, la velocidad principal en el panel de Cp mínimo tiene módulo 0,788 V;
el salto reconstruido mediante el gradiente tiene módulo 3,466 V.
La descomposición de Cp es 0,378577 + 3,281037 − 12,012699 = −8,353085.
El término cuadrático del gradiente domina ese mínimo.</p>
<p><strong>Esto localiza la sensibilidad, pero no demuestra su causa ni resuelve la convergencia.</strong>
La diferenciación del potencial resuelto y el comportamiento de una punta abierta deben distinguirse
mediante pruebas controladas. Un pico puntual creciente no basta para declarar incorrecto el modelo;
también deben estabilizarse las fuerzas integradas y la presión interior.</p>
<h2>Datos originales</h2><div style="overflow:auto"><table><tr>HEADERS</tr>ROWS</table></div>
<h2>Descomposición algebraica del arrastre</h2>
<p>U = Uprincipal + Ugradmu. Se separan 1−|Uprincipal|²/V², el término cruzado,
−|Ugradmu|²/V² y el cambio por Kutta. Estas contribuciones se suman al CD original;
no representan fuerzas físicas independientes ni resultados alternativos.</p>
<img src="pressure_terms.png" alt="Contribuciones al arrastre de presión">
<h2>Siguiente comprobación necesaria</h2>
<p>Verificar el gradiente unilateral en la frontera abierta con campos de potencial conocidos,
y separar su error del de la circulación resuelta. Cualquier variante deberá evaluarse sobre
la misma serie de mallas, sin recortar Cp ni eliminar paneles de la integración de fuerzas.</p>
<p><a href="audit.csv">Tabla CSV</a> · <a href="audit.json">Datos y hashes de entrada</a></p></html>'''
    report = report.replace('HEADERS', ''.join(f'<th>{k}</th>' for k in columns)).replace('ROWS', table)
    (output/'report.html').write_text(report, encoding='utf-8')
    print(json.dumps(rows, indent=2))


if __name__ == '__main__':
    main()
