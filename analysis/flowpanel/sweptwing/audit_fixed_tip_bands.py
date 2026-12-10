"""Exact geometric band integration of saved piecewise-constant parent Cp."""
from pathlib import Path
import hashlib
import json
import sys
import tomllib
import numpy as np

ROOT = Path(__file__).resolve().parents[3]


def clip(poly, bound, above):
    result = []
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
        ina = a[1] >= bound if above else a[1] <= bound
        inb = b[1] >= bound if above else b[1] <= bound
        if ina:
            result.append(a)
        if ina != inb:
            result.append(a+(b-a)*((bound-a[1])/(b[1]-a[1])))
    return np.array(result).reshape(-1, 3)


def vector(poly):
    if len(poly) < 3:
        return np.zeros(3)
    # Local coordinates avoid cancellation at narrow bands.
    p = poly-poly[0]
    return np.cross(p[1:-1], p[2:]).sum(axis=0)/2


def run(name, solved_study='parent_cross_20261101', reconstructed_study='parent_cross_final_20261101'):
    base = ROOT/'exports/flowpanel/weber'
    folder = base/solved_study/name
    rec = base/reconstructed_study/name
    audit = tomllib.loads((folder/'audit.toml').read_text()); source = Path(audit['source'])
    for f, h in audit['source_hashes'].items():
        assert hashlib.sha256((source/f).read_bytes()).hexdigest() == h
    cfg = tomllib.loads((source/'case.toml').read_text())
    nodes = np.loadtxt(source/'nodes_C.csv', delimiter=',')
    cells = np.loadtxt(source/'cells_C.csv', delimiter=',', dtype=int)-1
    triangles = nodes[cells]
    av = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])/2
    cp = np.repeat(np.loadtxt(rec/'quadratic_candidate_cp.csv', delimiter=','), 2)
    alpha = np.deg2rad(cfg['aoa_deg']); drag = np.array([np.cos(alpha), 0., np.sin(alpha)])
    lift = np.array([-np.sin(alpha), 0., np.cos(alpha)])
    half = cfg['bref_m']/2
    edges = np.array([0., .005, .01, .024892, .06223, .12446, half])
    accumulated = np.zeros_like(av); rows = []
    for low, high in zip(edges[:-1], edges[1:]):
        band = np.zeros_like(av)
        for sign in (-1, 1):
            lo, hi = sorted((sign*(half-high), sign*(half-low)))
            inside = (triangles[:, :, 1].min(axis=1) >= lo) & (triangles[:, :, 1].max(axis=1) <= hi)
            band[inside] += av[inside]
            cut = (~inside) & (triangles[:, :, 1].max(axis=1) > lo) & (triangles[:, :, 1].min(axis=1) < hi)
            for i in np.flatnonzero(cut):
                band[i] += vector(clip(clip(triangles[i], lo, True), hi, False))
        accumulated += band
        force = -(cp[:, None]*band).sum(axis=0)/cfg['sref_m2']
        area = np.linalg.norm(band, axis=1)
        rows.append(dict(distance_min_mm=1000*low, distance_max_mm=1000*high,
                         area_m2=float(area.sum()), CL=float(force@lift), CD=float(force@drag),
                         CD_axial=float(force[0]*drag[0]), CD_vertical=float(force[2]*drag[2]),
                         Cp_area_RMS=float(np.sqrt(np.average(cp**2, weights=area))),
                         intersected_triangles=int(np.count_nonzero(area > 0))))
    np.testing.assert_allclose(accumulated, av, atol=1e-13, rtol=1e-10)
    cf = -(cp[:, None]*av).sum(axis=0)/cfg['sref_m2']
    np.testing.assert_allclose([sum(r['CL'] for r in rows), sum(r['CD'] for r in rows)], [cf@lift, cf@drag], atol=1e-12, rtol=0)
    return dict(case=name, triangles=len(cells), CL=float(cf@lift), CD=float(cf@drag), bands=rows)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=False)
    # Analytic unit right triangle, split at y=0.5: areas 3/8 and 1/8.
    tri = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    np.testing.assert_allclose(vector(clip(tri, .5, False)), [0, 0, .375], atol=1e-14)
    np.testing.assert_allclose(vector(clip(tri, .5, True)), [0, 0, .125], atol=1e-14)
    names = ('c122_s36', 'c122_s54', 'c122_s81', 'c183_s81') if len(sys.argv)==2 else sys.argv[4:]
    studies = [] if len(sys.argv)==2 else sys.argv[2:4]
    cases = [run(n,*studies) for n in names]
    result = dict(scope='Saved quadratic Cp constant per parent; exact triangle clipping in fixed physical bands on both tips. No new solve or sub-panel pressure resolution. Band sums reproduce full forces.', cases=cases)
    (out/'audit.json').write_text(json.dumps(result, indent=2))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 5), constrained_layout=True)
    for c in cases:
        ax.plot(np.arange(6), [r['CD'] for r in c['bands']], 'o-', label=c['case'])
    ax.set_xticks(np.arange(6), [f"{r['distance_min_mm']:g}-{r['distance_max_mm']:g}" for r in cases[0]['bands']], rotation=20)
    ax.set(xlabel='Distance from each tip (mm), both halves summed', ylabel='Signed contribution to CD', title='Fixed physical bands: saved grouped solution')
    ax.grid(alpha=.3); ax.legend(); fig.savefig(out/'bands.png', dpi=160); plt.close(fig)
    tables = ''
    for c in cases:
        tables += '<h2>'+c['case']+'</h2><table><tr><th>mm</th><th>CD</th><th>Axial</th><th>Vertical</th></tr>'
        tables += ''.join(f"<tr><td>{r['distance_min_mm']:g}–{r['distance_max_mm']:g}</td><td>{r['CD']:.9f}</td><td>{r['CD_axial']:.9f}</td><td>{r['CD_vertical']:.9f}</td></tr>" for r in c['bands'])+'</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px sans-serif;margin:40px}td,th{padding:9px;border-bottom:1px solid #ddd}img{max-width:100%}</style><h1>CD en bandas físicas de las puntas</h1><p>'+result['scope']+'</p><p>El recorte geométrico conserva fuerzas, pero no añade resolución al Cp del panel. La franja 0–24,892 mm sigue requiriendo refinamiento para una validación local.</p><img src="bands.png">'+tables, encoding='utf-8')
    print(json.dumps(cases, indent=2))


if __name__ == '__main__':
    main()
