"""Known exterior solution and fixed physical wing rays, kept distinct."""
from pathlib import Path
import sys
import tomllib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    sphere, wing = map(Path, sys.argv[1:3])
    analytic = tomllib.loads((sphere / 'audit.toml').read_text())
    audit = tomllib.loads((wing / 'boundary_refinement.toml').read_text())
    assert analytic['complete'] and audit['complete']
    names = ['c36_s16', 'c36_s24', 'c36_s36']
    distances = [.1, .03, .01, .003, .001, 0.]
    base = np.loadtxt(wing / 'targets_5.csv', delimiter=',')
    geometry_checks = []
    # Verify actual ray targets lie on/outside each mesh's upper/lower surface.
    for name in names:
        saved = wing.parent / 'parent_panel_control' / name
        source = Path(tomllib.loads((saved / 'audit.toml').read_text())['source'])
        nodes = np.loadtxt(source / 'nodes_C.csv', delimiter=',')
        cells = np.loadtxt(source / 'cells_C.csv', delimiter=',', dtype=int)-1
        triangles = nodes[cells]
        a = triangles[:, 0]; e = triangles[:, 1]-a; f = triangles[:, 2]-a
        determinant = e[:, 0]*f[:, 1]-e[:, 1]*f[:, 0]
        max_base_error = 0.; min_clearance = float('inf')
        for index in range(6):
            points = np.loadtxt(wing / f'targets_{index}.csv', delimiter=',')
            for p, original in zip(points, base):
                sign = 1 if original[2] > 0 else -1
                dx, dy = p[0]-a[:, 0], p[1]-a[:, 1]
                with np.errstate(divide='ignore', invalid='ignore'):
                    u = (dx*f[:, 1]-dy*f[:, 0])/determinant
                    v = (e[:, 0]*dy-e[:, 1]*dx)/determinant
                inside = (u >= -1e-9)&(v >= -1e-9)&(u+v <= 1+1e-9)&(sign*triangles.mean(axis=1)[:, 2] > 0)
                if not inside.any():
                    assert index != 5, 'Surface endpoint outside planform'
                    continue
                heights = a[inside, 2]+u[inside]*e[inside, 2]+v[inside]*f[inside, 2]
                clearance = np.min(sign*(p[2]-heights))
                if index == 5:
                    max_base_error = max(max_base_error, float(np.max(np.abs(p[2]-heights))))
                else:
                    min_clearance = min(min_clearance, float(clearance))
        assert max_base_error < 1e-8 and min_clearance > -1e-9
        geometry_checks.append(dict(case=name, surface_error_m=max_base_error, minimum_vertical_clearance_m=min_clearance))
    rows = []
    for old, new in zip(names, names[1:]):
        for i, distance in enumerate(distances):
            delta = np.loadtxt(wing / f'{new}_fixed_{i}.csv', delimiter=',')-np.loadtxt(wing / f'{old}_fixed_{i}.csv', delimiter=',')
            rows.append(dict(old=old, new=new, distance=distance, vector_rms_mps=float(np.sqrt(np.mean(np.sum(delta*delta, axis=1))))))
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for d in sorted({r['distance_over_radius'] for r in analytic['cases']}):
        rs = [r for r in analytic['cases'] if r['distance_over_radius'] == d]
        axes[0].loglog([r['panels'] for r in rs], [r['velocity_RMS_error'] for r in rs], 'o-', label=f'd/R={d}')
    axes[0].set(title='Sphere: error against analytic velocity', xlabel='Triangles', ylabel='Vector RMS error / freestream')
    for old, new in zip(names, names[1:]):
        rs = [r for r in rows if r['old'] == old and r['distance'] > 0]
        axes[1].loglog([r['distance'] for r in rs], [r['vector_rms_mps'] for r in rs], 'o-', label=f'{old} → {new}')
    axes[1].set(title='Wing: change between span meshes', xlabel='Fixed normal distance / chord', ylabel='Vector RMS change (m/s)')
    for ax in axes:
        ax.grid(True, alpha=.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(wing / 'surface_limit.png', dpi=160); plt.close(fig)
    (wing / 'surface_limit_summary.json').write_text(json.dumps(dict(wing_pairs=rows, geometry_checks=geometry_checks, sphere=analytic), indent=2))
    table = ''.join(f"<tr><td>{r['old']} → {r['new']}</td><td>{r['distance']}</td><td>{r['vector_rms_mps']:.7g}</td></tr>" for r in rows)
    (wing / 'surface_limit_report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Campo exterior y límite superficial</title><style>body{{font:18px system-ui;max-width:1200px;margin:40px auto}}
    img{{max-width:100%}}td,th{{padding:9px;border-bottom:1px solid #ddd}}</style>
    <h1>Refinamiento a distancia fija y acercamiento a la superficie</h1>
    <p>Esfera: 256 puntos físicos idénticos por distancia, cuatro soluciones triangulares y comparación analítica.
    Ala: 1.168 puntos físicos idénticos por distancia, tres soluciones agrupadas guardadas, solo refinamiento en envergadura.
    Se verificó que los extremos están sobre las tres superficies y los puntos desplazados están fuera de ellas.</p>
    <img src="surface_limit.png" alt="Errores de esfera y diferencias entre mallas del ala">
    <table><tr><th>Par de mallas</th><th>Distancia/cuerda</th><th>Cambio RMS vectorial (m/s)</th></tr>{table}</table>
    <p>La esfera verifica el evaluador compartido con incógnitas triangulares, no el solver agrupado ni la estela del ala.
    Las diferencias del ala no son errores contra una solución exacta. No se añade corrección de gradiente al campo exterior.
    No se ajustan coeficientes ni se declara convergencia global.</p></html>''', encoding='utf-8')
    print(json.dumps(dict(rows=rows, geometry_checks=geometry_checks), indent=2))


if __name__ == '__main__':
    main()
