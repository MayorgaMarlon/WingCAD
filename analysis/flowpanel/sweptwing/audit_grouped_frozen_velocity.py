"""Frozen grouped solution: exact velocity/pressure/force attribution, no new solve."""
from pathlib import Path
import hashlib
import json
import sys
import tomllib

import numpy as np

ROOT = Path(__file__).resolve().parents[3]


def run(name, output):
    base = ROOT / 'exports/flowpanel/weber'
    solved = base / 'parent_cross_20261101' / name
    reconstructed = base / 'parent_cross_final_20261101' / name
    audit = tomllib.loads((solved / 'audit.toml').read_text())
    source = Path(audit['source'])
    for filename, digest in audit['source_hashes'].items():
        assert hashlib.sha256((source / filename).read_bytes()).hexdigest() == digest
    cfg = tomllib.loads((source / 'case.toml').read_text())
    read = lambda folder, filename: np.loadtxt(folder / filename, delimiter=',')
    nodes = read(source, 'nodes_C.csv')
    cells = read(source, 'cells_C.csv').astype(int) - 1
    triangles = nodes[cells]
    av = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])/2
    parent_av = av[::2]+av[1::2]
    area = np.linalg.norm(parent_av, axis=1)
    normal = parent_av/area[:, None]
    centers = read(solved, 'centers.csv')
    principal = read(solved, 'principal_direct.csv')
    np.testing.assert_allclose(principal, read(reconstructed, 'principal.csv'), atol=1e-9, rtol=0)
    linear = read(reconstructed, 'legacy_gradient.csv')
    quadratic = read(reconstructed, 'quadratic_gradient.csv')
    np.testing.assert_allclose(linear, read(solved, 'gradient_direct.csv'), atol=1e-9, rtol=0)
    speed = cfg['speed_mps']
    alpha = np.deg2rad(cfg['aoa_deg'])
    drag = np.array([np.cos(alpha), 0., np.sin(alpha)])
    lift = np.array([-np.sin(alpha), 0., np.cos(alpha)])
    owners = {}
    for i, cell in enumerate(cells):
        for a, b in zip(cell, np.roll(cell, -1)):
            owners.setdefault(tuple(sorted((int(a), int(b)))), []).append(i//2)
    te = [pair for edge, pair in owners.items() if len(pair) == 2
          and all(v % cfg['contour_intervals'] == 0 for v in edge)]

    def paired(values):
        result = values.copy()
        for a, b in te:
            result[a] = result[b] = (values[a]+values[b])/2
        return result

    def force(cp):
        return -cp[:, None]*parent_av/cfg['sref_m2']

    coefficients = []
    for label, gradient in [('legacy', linear), ('quadratic_candidate', quadratic)]:
        velocity = principal+gradient
        np.testing.assert_allclose(velocity, read(reconstructed, label+'_velocity.csv'), atol=1e-9, rtol=0)
        raw = 1-np.sum(velocity**2, axis=1)/speed**2
        np.testing.assert_allclose(raw, read(reconstructed, label+'_cp_raw.csv'), atol=1e-10, rtol=0)
        cp = paired(raw)
        np.testing.assert_allclose(cp, read(reconstructed, label+'_cp.csv'), atol=1e-10, rtol=0)
        cf = force(cp).sum(axis=0)
        coefficients.append(dict(method=label, CL=float(cf@lift), CD=float(cf@drag)))
        assert np.max(abs(np.sum(gradient*normal, axis=1))) < 1e-8

    # Exact Bernoulli identity. Coordinate contributions sum to the full Cp change.
    difference = quadratic-linear
    terms = -(2*(principal+linear)*difference+difference**2)/speed**2
    raw_change = read(reconstructed, 'quadratic_candidate_cp_raw.csv')-read(reconstructed, 'legacy_cp_raw.csv')
    np.testing.assert_allclose(terms.sum(axis=1), raw_change, atol=1e-10, rtol=0)
    terms = np.column_stack([paired(terms[:, k]) for k in range(3)])
    cp_change = terms.sum(axis=1)
    delta_force = force(cp_change)
    np.testing.assert_allclose(delta_force.sum(axis=0)@drag,
                               coefficients[1]['CD']-coefficients[0]['CD'], atol=1e-12, rtol=0)
    eta = 2*abs(centers[:, 1])/cfg['bref_m']
    xc = (centers[:, 0]-abs(centers[:, 1]))/.49784
    # Disjoint regions, with tips/root taking precedence over chordwise edges.
    masks = [eta >= .95, eta < .05, (eta >= .05) & (eta < .95) & (xc < .05),
             (eta >= .05) & (eta < .95) & (xc > .95),
             (eta >= .05) & (eta < .95) & (xc >= .05) & (xc <= .95)]
    assert np.all(np.sum(masks, axis=0) == 1)
    regions = []
    for label, mask in zip(['tips', 'root', 'leading_edge', 'trailing_edge', 'interior'], masks):
        cf = delta_force[mask].sum(axis=0)
        regions.append(dict(region=label, delta_CD=float(cf@drag), delta_CL=float(cf@lift),
                            Cp_change_RMS=float(np.sqrt(np.average(cp_change[mask]**2, weights=area[mask])))))
    row = dict(case=name, triangles=len(cells), coefficients=coefficients, regions=regions,
               delta_CD_by_velocity_component={axis: float(force(terms[:, k]).sum(axis=0)@drag)
                                               for k, axis in enumerate('xyz')},
               normal_velocity_max=float(np.max(abs(np.sum(principal*normal, axis=1)))),
               delta_velocity_relative_RMS=float(np.sqrt(np.average(np.sum(difference**2, axis=1), weights=area))/speed),
               Cp_change_RMS=float(np.sqrt(np.average(cp_change**2, weights=area))))
    row['sum_absolute_regional_delta_CD'] = float(sum(abs(r['delta_CD']) for r in regions))
    row['net_delta_CD'] = float(delta_force.sum(axis=0)@drag)
    np.testing.assert_allclose(sum(r['delta_CD'] for r in regions), row['net_delta_CD'], atol=1e-12, rtol=0)
    np.savetxt(output/(name+'_panel_changes.csv'), np.column_stack((xc, eta, cp_change, delta_force@drag)),
               delimiter=',', header='x_over_c,abs_2y_over_b,delta_Cp,delta_CD', comments='')
    return row


def main():
    output = Path(sys.argv[1]).resolve()
    output.mkdir(parents=True, exist_ok=False)
    rows = [run(name, output) for name in ['c122_s36', 'c122_s54', 'c122_s81', 'c183_s81']]
    result = dict(scope='Same grouped strengths, principal velocities, targets, normals, wake and TE pressure rule. Linear versus quadratic reconstruction only. Not a comparison to native FLOWPanel or proof of aerodynamic accuracy.', rows=rows)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    labels = [r['case'].replace('c', '').replace('_s', ' / ') for r in rows]
    for j, label in enumerate(['Linear reconstruction', 'Quadratic reconstruction']):
        axes[0].plot(labels, [r['coefficients'][j]['CD'] for r in rows], 'o-', label=label)
    axes[0].set(ylabel='Inviscid CD', xlabel='Chord / half-span intervals', title='Frozen grouped solution at each mesh')
    axes[0].legend()
    for j, label in enumerate(['Tips', 'Root', 'Leading edge', 'Trailing edge', 'Interior']):
        axes[1].plot(labels, [r['regions'][j]['Cp_change_RMS'] for r in rows], 'o-', label=label)
    axes[1].set(yscale='log', ylabel='Area RMS of Cp difference', xlabel='Chord / half-span intervals', title='Difference between reconstructions (not exact error)')
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=.25)
    fig.savefig(output/'reconstruction_comparison.png', dpi=160)
    plt.close(fig)
    (output/'audit.json').write_text(json.dumps(result, indent=2))
    table = ''.join(f"<tr><td>{r['triangles']}</td><td>{r['coefficients'][0]['CD']:.9f}</td><td>{r['coefficients'][1]['CD']:.9f}</td><td>{r['Cp_change_RMS']:.6g}</td></tr>" for r in rows)
    regions = ''.join(f"<tr><td>{r['region']}</td><td>{r['delta_CD']:.9g}</td><td>{r['Cp_change_RMS']:.6g}</td></tr>" for r in rows[-1]['regions'])
    (output/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Grouped frozen velocity</title><style>body{font:18px sans-serif;max-width:1100px;margin:40px auto}td,th{padding:12px;border-bottom:1px solid #ddd}table{border-collapse:collapse}img{width:100%}</style><h1>Velocidad agrupada: control congelado</h1><p>'+result['scope']+'</p><p>Se reutilizan soluciones guardadas; no se modifica el ejecutable ni el solver. Los primeros tres casos refinan en envergadura; el último refina en cuerda. No constituyen una secuencia uniforme.</p><img src="reconstruction_comparison.png" alt="CD and regional Cp differences"><table><tr><th>Triángulos</th><th>CD lineal</th><th>CD cuadrático</th><th>RMS cambio Cp</th></tr>'+table+'</table><h2>Última malla: atribución regional</h2><table><tr><th>Región</th><th>ΔCD</th><th>RMS cambio Cp</th></tr>'+regions+'</table><p>Las contribuciones firmadas se suman al cambio total. No son porcentajes de error ni identifican por sí solas cuál método es correcto. La diferencia de presión en las puntas aumenta en esta serie mientras se compensan contribuciones de CD. No se demuestra convergencia local ni se explica toda la diferencia con el tutorial.</p>', encoding='utf-8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
