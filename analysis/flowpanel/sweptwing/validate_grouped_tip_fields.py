"""Known smooth and square-root-edge fields on actual grouped tip stencils.

Diagnostic only: does not solve aerodynamics or change production reconstruction.
"""
from pathlib import Path
import hashlib
import json
import sys
import tomllib
import numpy as np

ROOT = Path(__file__).resolve().parents[3]


def run(name):
    base = ROOT/'exports/flowpanel/weber'
    folder = base/'parent_cross_20261101'/name
    reconstructed = base/'parent_cross_final_20261101'/name
    audit = tomllib.loads((folder/'audit.toml').read_text())
    source = Path(audit['source'])
    for f, digest in audit['source_hashes'].items():
        assert hashlib.sha256((source/f).read_bytes()).hexdigest() == digest
    cfg = tomllib.loads((source/'case.toml').read_text())
    read = lambda p, f: np.loadtxt(p/f, delimiter=',')
    nodes = read(source, 'nodes_C.csv'); cells = read(source, 'cells_C.csv').astype(int)-1
    centers = read(folder, 'centers.csv'); gamma = read(folder, 'gamma.csv')
    tri = nodes[cells]
    av = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])/2
    area = np.linalg.norm(av, axis=1)
    normals = av[::2]/area[::2, None]
    np.testing.assert_allclose(normals, av[1::2]/area[1::2, None], atol=1e-8, rtol=0)
    owners = {}; adjacent = [set() for _ in gamma]
    for i, cell in enumerate(cells):
        for a, b in zip(cell, np.roll(cell, -1)):
            owners.setdefault(tuple(sorted((int(a), int(b)))), []).append(i//2)
    nc = cfg['contour_intervals']
    for edge, pair in owners.items():
        if len(pair) != 2 or all(v % nc == 0 for v in edge):
            continue
        a, b = pair
        if a != b:
            adjacent[a].add(b); adjacent[b].add(a)
    eta = 2*centers[:, 1]/cfg['bref_m']
    assert np.max(abs(eta)) < 1
    # Smooth layer has fixed physical width; square-root tests an unbounded
    # derivative at the exact edge. Neither is asserted to be the wing solution.
    smooth = np.exp(-20*(1-eta**2))
    edge = np.sqrt(1-eta**2)
    values = np.column_stack((gamma, smooth, edge))
    derivatives = np.column_stack((40*eta*smooth, -eta/edge))*2/cfg['bref_m']
    selected = np.flatnonzero(abs(eta) >= .95)
    gradients = np.zeros((2, len(selected), 2, 3))
    replay = 0.; fallback = 0
    saved = [read(reconstructed, 'legacy_gradient.csv'), read(reconstructed, 'quadratic_gradient.csv')]
    for k, i in enumerate(selected):
        seen = {i}; front = {i}
        for _ in range(2):
            nxt = {j for p in front for j in adjacent[p] if j not in seen and normals[j]@normals[i] > .5}
            seen.update(nxt); front = nxt
        ids = np.array(sorted(seen-{i}), dtype=int)
        tangent = nodes[cells[2*i, 1]]-nodes[cells[2*i, 0]]
        tangent /= np.linalg.norm(tangent)
        basis = np.column_stack((tangent, np.cross(normals[i], tangent)))
        delta = centers[ids]-centers[i]; design = delta@basis
        scale = np.sqrt(np.mean(design**2, axis=0)); weights = 1/np.linalg.norm(delta, axis=1)
        normalized = design/scale
        rhs = (values[ids]-values[i])*weights[:, None]
        linear = np.linalg.lstsq(normalized*weights[:, None], rhs, rcond=1e-12)[0]
        Q = np.column_stack((normalized, normalized[:, 0]**2, normalized[:, 0]*normalized[:, 1], normalized[:, 1]**2))
        W = Q*weights[:, None]; sv = np.linalg.svd(W, compute_uv=False)
        if len(sv) < 5 or sv[-1] <= sv[0]*1e-10:
            quadratic = linear; fallback += 1
        else:
            quadratic = np.linalg.lstsq(W, rhs, rcond=1e-10)[0][:2]
        for m, fit in enumerate((linear, quadratic)):
            result = (-.5*basis@(fit/scale[:, None])).T
            replay = max(replay, float(np.max(abs(result[0]-saved[m][i]))))
            gradients[m, k] = result[1:]
    assert replay < 1e-9
    exact = np.zeros((len(selected), 2, 3)); exact[:, :, 1] = derivatives[selected]
    exact -= normals[selected, None, :]*np.sum(exact*normals[selected, None, :], axis=2)[:, :, None]
    exact *= -.5
    weights = (area[::2]+area[1::2])[selected]
    rows = []
    for m, method in enumerate(('linear', 'quadratic')):
        for f, field in enumerate(('smooth_fixed_width', 'square_root_edge')):
            error = np.linalg.norm(gradients[m, :, f]-exact[:, f], axis=1)
            norm = np.sqrt(np.average(np.sum(exact[:, f]**2, axis=1), weights=weights))
            rows.append(dict(method=method, field=field,
                             relative_RMS=float(np.sqrt(np.average(error**2, weights=weights))/norm),
                             absolute_RMS=float(np.sqrt(np.average(error**2, weights=weights))),
                             max_error=float(error.max())))
    return dict(case=name, triangles=len(cells), tip_parents=len(selected),
                replay_max_error=replay, fallbacks=fallback, rows=rows)


def main():
    output = Path(sys.argv[1]); output.mkdir(parents=True, exist_ok=False)
    cases = []
    for name in ['c122_s36', 'c122_s54', 'c122_s81', 'c183_s81']:
        result = run(name); cases.append(result); print(json.dumps(result), flush=True)
    (output/'audit.json').write_text(json.dumps(dict(
        scope='Known prescribed fields; actual saved grouped stencils replayed against solved gamma. Square-root derivative is singular at edge: no uniform-convergence claim. No pressure or aerodynamic solve validation.', cases=cases), indent=2))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for ax, field in zip(axes, ('smooth_fixed_width', 'square_root_edge')):
        for method in ('linear', 'quadratic'):
            ys = [next(r['relative_RMS'] for r in c['rows'] if r['field'] == field and r['method'] == method) for c in cases]
            ax.plot([c['case'] for c in cases], ys, 'o-', label=method)
        ax.set(title=field, ylabel='Relative gradient RMS error', yscale='log')
        ax.tick_params(axis='x', rotation=20); ax.grid(alpha=.3); ax.legend()
    fig.savefig(output/'errors.png', dpi=160); plt.close(fig)
    (output/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Tip gradient validation</title><h1>Gradientes en las puntas: campos conocidos</h1><p>Reproducción verificada de los ajustes guardados. Campo suave de ancho físico fijo y campo de raíz cuadrada con derivada singular. Los primeros tres casos refinan en envergadura; el último en cuerda. Esta prueba no representa una nueva simulación aerodinámica.</p><img style="max-width:100%" src="errors.png"><pre>'+json.dumps(cases, indent=2)+'</pre>', encoding='utf-8')


if __name__ == '__main__':
    main()
