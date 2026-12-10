"""Audit saved parent velocities and report the separate analytic sphere test."""
from pathlib import Path
import sys
import json
import tomllib
import hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def audit_parent(folder):
    audit = tomllib.loads((folder/'audit.toml').read_text())
    source = Path(audit['source'])
    for filename, digest in audit.get('source_hashes', {}).items():
        assert hashlib.sha256((source/filename).read_bytes()).hexdigest() == digest
    cfg = tomllib.loads((source/'case.toml').read_text())
    nodes = np.loadtxt(source/'nodes_C.csv', delimiter=',')
    cells = np.loadtxt(source/'cells_C.csv', delimiter=',', dtype=int)-1
    tri = nodes[cells]
    area_vector = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])/2
    areas = np.linalg.norm(area_vector, axis=1)
    normals = area_vector/areas[:, None]
    np.testing.assert_allclose(normals[::2], normals[1::2], atol=1e-8, rtol=0)
    velocity = np.loadtxt(folder/'velocity.csv', delimiter=',')
    raw = np.loadtxt(folder/'cp_raw.csv', delimiter=',')
    cp = np.loadtxt(folder/'cp.csv', delimiter=',')
    assert np.isfinite(velocity).all()
    formula = 1-np.sum(velocity**2, axis=1)/cfg['speed_mps']**2
    np.testing.assert_allclose(raw, formula, atol=1e-12, rtol=0)
    # Reconstruct actual TE adjacency; do not assume neighboring panel numbers.
    owners = {}
    nc = cfg['contour_intervals']
    for i, cell in enumerate(cells):
        for a, b in zip(cell, np.roll(cell, -1)):
            if a % nc == 0 and b % nc == 0:
                owners.setdefault(tuple(sorted((int(a), int(b)))), []).append(i//2)
    expected = raw.copy()
    for pair in owners.values():
        assert len(pair) == 2
        expected[pair] = np.mean(raw[pair])
    np.testing.assert_allclose(cp, expected, atol=1e-12, rtol=0)
    normal_speed = np.sum(velocity*normals[::2], axis=1)
    # Removing numerical normal speed must not materially alter Cp at these centers.
    tangential = velocity-normal_speed[:, None]*normals[::2]
    cp_tangent = 1-np.sum(tangential**2, axis=1)/cfg['speed_mps']**2
    assert np.max(np.abs(cp_tangent-raw)) < 1e-12
    return dict(case=folder.name, triangles=len(cells),
                normal_speed_max_mps=float(np.max(np.abs(normal_speed))),
                bernoulli_max_difference=float(np.max(np.abs(raw-formula))),
                te_correction_max_difference=float(np.max(np.abs(cp-raw))),
                corrected_parents=int(np.count_nonzero(cp != raw)),
                pressure_pairing_max_difference=float(np.max(np.abs(cp-expected))))


def main():
    output = Path(sys.argv[1]).resolve()
    sphere = tomllib.loads((output/'audit.toml').read_text())
    assert sphere['complete']
    parent_root = output.parent/'parent_panel_control'
    parents = [audit_parent(parent_root/n) for n in ['c24_s16','c36_s24','c54_s36','c81_s54','c122_s81']]
    (output/'parent_consistency.json').write_text(json.dumps(parents, indent=2))
    cases = sphere['cases']
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for key, label in [('principal_velocity_error_rms','Before gradient'), ('surface_velocity_error_rms','After LS gradient')]:
        axes[0].loglog([r['panels'] for r in cases], [r[key] for r in cases], 'o-', label=label)
    axes[0].set(xlabel='Triangles', ylabel='Surface velocity vector RMS error / Uinf')
    axes[0].legend()
    axes[1].loglog([r['panels'] for r in cases], [r['Cp_error_rms'] for r in cases], 'o-')
    axes[1].set(xlabel='Triangles', ylabel='Cp RMS error')
    for ax in axes: ax.grid(True, alpha=.3)
    fig.tight_layout();fig.savefig(output/'surface_velocity.png', dpi=160);plt.close(fig)
    rows = ''.join(f"<tr><td>{r['panels']}</td><td>{r['principal_velocity_error_rms']:.7g}</td><td>{r['surface_velocity_error_rms']:.7g}</td><td>{r['Cp_error_rms']:.7g}</td></tr>" for r in cases)
    prows = ''.join(f"<tr><td>{r['triangles']}</td><td>{r['normal_speed_max_mps']:.4g}</td><td>{r['bernoulli_max_difference']:.3g}</td><td>{r['te_correction_max_difference']:.5g}</td></tr>" for r in parents)
    (output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Validación de velocidad superficial</title><style>body{{font:18px system-ui;max-width:1150px;margin:40px auto}}
    img{{max-width:100%}}td,th{{padding:10px;border-bottom:1px solid #ddd;text-align:left}}</style>
    <h1>Velocidad superficial antes de calcular Cp</h1>
    <p>Esfera de radio 1 y corriente de velocidad 1: velocidad exacta 1,5(eₓ − r̂ₓr̂).
    Valores en centros planos comparados con la solución analítica en su proyección radial; incluye error geométrico.</p>
    <img src="surface_velocity.png" alt="Errores de velocidad y Cp en esfera">
    <table><tr><th>Triángulos</th><th>Error velocidad sin gradiente</th><th>Error velocidad con gradiente LS</th><th>Error Cp</th></tr>{rows}</table>
    <h2>Consistencia del ala agrupada guardada</h2>
    <table><tr><th>Triángulos</th><th>Máximo |V normal| (m/s)</th><th>Diferencia Bernoulli</th><th>Máxima modificación de Cp en salida</th></tr>{prows}</table>
    <p>Se comprueba Cp crudo = 1 − |V|²/U∞² y el promedio de Cp únicamente en los pares reales del borde de salida.
    Esto verifica consistencia interna en los centros del ala, no exactitud ni convergencia.
    La esfera usa incógnitas triangulares y el gradiente LS de esa ruta: no valida la reconstrucción específica de paneles agrupados.</p></html>''', encoding='utf-8')
    print(json.dumps(dict(sphere=cases, parent=parents), indent=2))


if __name__ == '__main__':
    main()
