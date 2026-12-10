"""Audit the fixed-solution root connectivity experiment without smoothing Cp."""
from pathlib import Path
import json
import sys
import tomllib
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk, B, C, Q, L, D
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def main():
    source = ROOT / 'exports/flowpanel/weber/root_connectivity_control'
    output = ROOT / 'analysis/flowpanel/sweptwing/results/root_connectivity_control'
    output.mkdir(parents=True, exist_ok=True)
    x, eta = np.meshgrid(np.linspace(.01, .99, 121), np.linspace(.05, .95, 25))
    rows, pairs, changes = [], [], []
    for family in ('cad', 'official'):
        samples, configs = {}, {}
        for level in ('coarse', 'medium', 'fine'):
            datasets = {}
            for variant in ('disconnected', 'welded'):
                folder = source / f'{family}_{level}' / variant
                cfg = tomllib.loads((folder / 'coefficients.toml').read_text())
                tri, cp, force = read_vtk(folder / 'wing.vtk')
                assert np.isfinite(cp).all()
                np.testing.assert_allclose(force.sum(axis=0) @ L / (Q*B*C), cfg['CL'], atol=1e-10)
                np.testing.assert_allclose(force.sum(axis=0) @ D / (Q*B*C), cfg['CD_inviscid'], atol=1e-10)
                center = tri.mean(axis=1)
                values = []
                for upper in (True, False):
                    mask = (center[:, 1] > 0) & ((center[:, 2] >= 0) == upper)
                    values.append(sample_panels(tri[mask], cp[mask], x, eta))
                samples[level, variant] = np.array(values)
                assert np.isfinite(samples[level, variant]).all()
                configs[level, variant] = cfg
                datasets[variant] = (tri, cp)
                rows.append(dict(family=family, level=level, variant=variant, panels=len(cp),
                                 CL=cfg['CL'], CD=cfg['CD_inviscid'], Cp_min=float(cp.min())))
            a, b = datasets['disconnected'], datasets['welded']
            np.testing.assert_allclose(a[0], b[0], atol=1e-10, rtol=0)
            changed = abs(a[1]-b[1]) > 1e-8
            changes.append(dict(family=family, level=level, changed_panels=int(changed.sum()),
                                max_changed_abs_eta=float(np.max(abs(a[0].mean(axis=1)[changed, 1])*2/B))))
        for variant in ('disconnected', 'welded'):
            for old, new in (('coarse', 'medium'), ('medium', 'fine')):
                a, b = configs[old, variant], configs[new, variant]
                delta = samples[new, variant]-samples[old, variant]
                cl = 100*abs(b['CL']/a['CL']-1)
                cd = 100*abs(b['CD_inviscid']/a['CD_inviscid']-1)
                rms, p95 = float(np.sqrt(np.mean(delta**2))), float(np.quantile(abs(delta), .95))
                pairs.append(dict(family=family, variant=variant, pair=f'{old} -> {new}',
                                  CL_percent=cl, CD_percent=cd, Cp_RMS=rms, Cp_p95=p95,
                                  passed=bool(cl <= 1 and cd <= 5 and rms <= .02 and p95 <= .05)))
    audit = dict(cases=rows, pairs=pairs, changed_regions=changes,
                 note='Fixed solved strengths and principal velocity; only derivative connectivity changes. No new flow solve. Two successive passing pairs required.',
                 inputs=json.loads((source/'inputs.json').read_text()))
    (output/'audit.json').write_text(json.dumps(audit, indent=2))
    def table(data):
        keys = list(data[0])
        return '<table><tr>'+''.join(f'<th>{k}</th>' for k in keys)+'</tr>'+''.join(
            '<tr>'+''.join(f'<td>{r[k]:.7g}</td>' if isinstance(r[k], float) else f'<td>{r[k]}</td>' for k in keys)+'</tr>' for r in data)+'</table>'
    (output/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Root connectivity control</title>'
        '<style>body{font:16px system-ui;margin:35px;color:#172b40}table{border-collapse:collapse;margin:25px 0}td,th{padding:9px;border-bottom:1px solid #ccc}</style>'
        '<h1>Root connectivity control</h1><p>'+audit['note']+'</p>'
        '<p>Same panel coordinates, normals, wake pairing and four-panel trailing-edge pressure averaging. '
        'Disconnected gradient, Cp and force reproduction are mandatory checks in the Julia runner. '
        'Fixed interior sampling: x/c 0.01–0.99, 2y/b 0.05–0.95, both surfaces. No smoothing or clipping.</p>'
        +table(rows)+table(pairs)+table(changes), encoding='utf-8')
    print(json.dumps(pairs, indent=2))


if __name__ == '__main__':
    main()
