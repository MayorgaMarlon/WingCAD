"""Integrate raw and corrected saved Cp; no solve or pressure modification."""
from pathlib import Path
import csv
import hashlib
import json
import sys
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def evaluate(folder):
    audit = tomllib.loads((folder/'audit.toml').read_text())
    assert audit['complete']
    source = Path(audit['source'])
    for filename, digest in audit.get('source_hashes', {}).items():
        assert hashlib.sha256((source/filename).read_bytes()).hexdigest() == digest
    cfg = tomllib.loads((source/'case.toml').read_text())
    nodes = np.loadtxt(source/'nodes_C.csv', delimiter=',')
    cells = np.loadtxt(source/'cells_C.csv', delimiter=',', dtype=int)-1
    tri = nodes[cells]
    av = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])/2
    parent_av = av[::2]+av[1::2]
    raw = np.loadtxt(folder/'cp_raw.csv', delimiter=',')
    corrected = np.loadtxt(folder/'cp.csv', delimiter=',')
    centers = np.loadtxt(folder/'centers.csv', delimiter=',')
    nc = cfg['contour_intervals']
    pairs = {}
    for i, cell in enumerate(cells):
        for a, b in zip(cell, np.roll(cell, -1)):
            if a % nc == 0 and b % nc == 0:
                pairs.setdefault(tuple(sorted((int(a), int(b)))), []).append(i//2)
    te = np.zeros(len(raw), dtype=bool)
    expected = raw.copy()
    for pair in pairs.values():
        assert len(pair) == 2
        te[pair] = True
        expected[pair] = np.mean(raw[pair])
    np.testing.assert_allclose(corrected, expected, atol=1e-12, rtol=0)
    # Geometric tip band: outer 10% of each semispan. Preserve TE overlap explicitly.
    tip = np.abs(2*centers[:, 1]/cfg['bref_m']) >= .9
    masks = {'te_without_tip': te & ~tip, 'tip_without_te': tip & ~te,
             'te_tip_overlap': te & tip, 'remainder': ~te & ~tip}
    np.testing.assert_array_equal(sum(m.astype(int) for m in masks.values()), np.ones(len(raw), dtype=int))
    alpha = np.deg2rad(cfg['aoa_deg'])
    drag = np.array([np.cos(alpha), 0., np.sin(alpha)])
    lift = np.cross(drag, [0., 1., 0.])
    q = .5*cfg['density_kg_m3']*cfg['speed_mps']**2
    qS = q*cfg['sref_m2']
    rows = []
    for region, mask in {'total': np.ones(len(raw), dtype=bool), **masks}.items():
        entry = dict(case=folder.name, triangles=len(cells), region=region, parents=int(mask.sum()))
        for label, cp in [('raw', raw), ('corrected', corrected)]:
            force = np.sum(-q*cp[mask, None]*parent_av[mask], axis=0)
            entry[label+'_CL'] = float(force@lift/qS)
            entry[label+'_CD'] = float(force@drag/qS)
        entry['delta_CL'] = entry['corrected_CL']-entry['raw_CL']
        entry['delta_CD'] = entry['corrected_CD']-entry['raw_CD']
        rows.append(entry)
    total = rows[0]
    np.testing.assert_allclose([total['corrected_CL'], total['corrected_CD']], [audit['CL'], audit['CD']], atol=1e-10, rtol=0)
    for field in ['raw_CL','raw_CD','corrected_CL','corrected_CD','delta_CL','delta_CD']:
        np.testing.assert_allclose(sum(r[field] for r in rows[1:]), total[field], atol=1e-12, rtol=0)
    for r in rows:
        if r['region'] in ('tip_without_te', 'remainder'):
            assert abs(r['delta_CL']) < 1e-14 and abs(r['delta_CD']) < 1e-14
    return rows


def main():
    output = Path(sys.argv[1]).resolve()
    output.mkdir(exist_ok=False)
    base = output.parent/'parent_panel_control'
    rows = [r for name in ['c24_s16','c36_s24','c54_s36','c81_s54','c122_s81'] for r in evaluate(base/name)]
    with (output/'forces.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    totals = [r for r in rows if r['region'] == 'total']
    changes = []
    for old, new in zip(totals, totals[1:]):
        changes.append(dict(old=old['triangles'], new=new['triangles'],
                            corrected_CD_change=new['corrected_CD']-old['corrected_CD'],
                            raw_CD_change=new['raw_CD']-old['raw_CD'],
                            correction_CD_change=new['delta_CD']-old['delta_CD']))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, quantity in zip(axes, ['CL','CD']):
        for label in ['raw','corrected']:
            ax.plot([r['triangles'] for r in totals], [r[label+'_'+quantity] for r in totals], 'o-', label=label)
        ax.set(xscale='log', xlabel='Triangles', ylabel=quantity);ax.grid(True, alpha=.3);ax.legend()
    fig.tight_layout();fig.savefig(output/'raw_vs_corrected.png', dpi=160);plt.close(fig)
    summary = ''.join(f"<tr><td>{r['triangles']}</td><td>{r['raw_CL']:.9g}</td><td>{r['corrected_CL']:.9g}</td><td>{r['raw_CD']:.9g}</td><td>{r['corrected_CD']:.9g}</td><td>{r['delta_CD']:.6g}</td></tr>" for r in totals)
    regional = ''.join(f"<tr><td>{r['triangles']}</td><td>{r['region']}</td><td>{r['raw_CD']:.8g}</td><td>{r['corrected_CD']:.8g}</td><td>{r['delta_CD']:.6g}</td></tr>" for r in rows if r['region'] != 'total')
    (output/'audit.json').write_text(json.dumps(dict(complete=True, totals=totals, changes=changes, regions=rows), indent=2))
    (output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Efecto del ajuste de presión del borde de salida</title><style>body{{font:18px system-ui;max-width:1250px;margin:40px auto}}img{{max-width:100%}}
    td,th{{padding:9px;text-align:left;border-bottom:1px solid #ddd}}</style>
    <h1>Fuerzas antes y después del ajuste de Cp</h1>
    <p>Mismas soluciones guardadas, áreas, normales y normalización. Se verifica la reproducción de CL/CD originales y que el ajuste solo modifica los pares reales de salida.</p>
    <img src="raw_vs_corrected.png" alt="CL y CD crudos y corregidos">
    <table><tr><th>Triángulos</th><th>CL crudo</th><th>CL corregido</th><th>CD crudo</th><th>CD corregido</th><th>ΔCD por ajuste</th></tr>{summary}</table>
    <h2>Contribuciones regionales a CD</h2><p>Partición sin doble conteo: salida sin punta, punta sin salida, intersección y resto.
    Punta significa |2y/b| ≥ 0,9; salida se identifica por conectividad, no por una banda arbitraria de cuerda.
    Todas las contribuciones usan el área de referencia del ala completa.</p>
    <table><tr><th>Triángulos</th><th>Región</th><th>CD crudo</th><th>CD corregido</th><th>ΔCD</th></tr>{regional}</table>
    <p>El cálculo crudo es un diagnóstico, no una sustitución del método. Este análisis no valida convergencia ni la exactitud del Cp subyacente.</p>
    <p><a href="forces.csv">CL/CD regionales CSV</a> · <a href="audit.json">Auditoría y cambios entre resoluciones</a></p></html>''', encoding='utf-8')
    print(json.dumps(dict(totals=totals, changes=changes), indent=2))


if __name__ == '__main__':
    main()
