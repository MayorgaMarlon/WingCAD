"""Summarize geometry-only controls without mixing pressure and wake drag."""
import json
import sys
import tomllib
from pathlib import Path
import numpy as np
from isolate_circulation_profile import distribution, comparison
from reconstruct_pressure import load_fields


def read_variant(folder):
    cfg = tomllib.loads((folder/'results/coefficients.toml').read_text())
    cfg['bref_m'] = 2.4892
    halves = [load_fields(folder/f'results/wing_{s}.vtk') for s in ('L', 'R')]
    for n,c,f in halves:
        t = n[c]
        orientation = np.sign(np.median(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])[:,2]*t.mean(axis=1)[:,2]))
        assert orientation in (-1,1)
        if orientation < 0:
            c[:] = c[:,[0,2,1]]
            f['Gamma'] *= -1
    nodes = np.vstack([h[0] for h in halves])
    cells = np.vstack((halves[0][1], halves[1][1]+len(halves[0][0])))
    _,idx,inv = np.unique(np.round(nodes,11),axis=0,return_index=True,return_inverse=True)
    d = distribution(nodes[idx],inv[cells],np.concatenate([h[2]['Gamma'] for h in halves]),cfg)
    return cfg,d


def main():
    folder = Path(sys.argv[1])
    a,ga = read_variant(folder/'native')
    b,gb = read_variant(folder/'cad_profile')
    audit = json.loads((folder/'input_audit.json').read_text())
    source = Path(__file__).resolve().parents[3]/'exports/flowpanel/weber/official_refinement'/audit['level']
    original = tomllib.loads((source/'coefficients.toml').read_text())
    for key in ('CL', 'CD_inviscid'):
        assert abs(a[key]-original[key]) < 1e-10, 'Native baseline failed'
    rows = []
    for label,cfg,d in [('Tutorial',a,ga),('CAD profile on tutorial stations',b,gb)]:
        rows.append(dict(case=label,CL_pressure=cfg['CL'],CD_pressure=cfg['CD_inviscid'],
                         CL_wake=d['CL_wake'],CD_trefftz=d['CD_trefftz']))
    change = {key:100*(rows[1][key]/rows[0][key]-1) for key in rows[0] if key!='case'}
    result = dict(panels=a['panels'],native_identity_passed=True,rows=rows,
                  relative_change_percent=change,circulation=comparison(ga,gb),input_audit=audit)
    (folder/'comparison.json').write_text(json.dumps(result,indent=2))
    table = ''.join('<tr><td>'+r['case']+'</td>'+''.join(f'<td>{r[k]:.9f}</td>' for k in change)+'</tr>' for r in rows)
    html = '''<!doctype html><meta charset="utf-8"><style>body{font:17px Arial;max-width:1100px;margin:40px auto;color:#16304a}td,th{padding:12px;border-bottom:1px solid #ddd}table{border-collapse:collapse}</style>
<h1>Control aislado del perfil CAD</h1><p>Se conservan las posiciones x/y, conectividad, condiciones, solución triangular y reconstrucción de presión del tutorial. Solo cambia z al contorno real del CAD. Las normales se recalculan porque cambia la superficie.</p>
<table><tr><th>Caso</th><th>CL presión</th><th>CD presión</th><th>CL estela</th><th>CD Trefftz</th></tr>'''+table+'</table><h2>Cambio porcentual al sustituir el perfil</h2><pre>'+json.dumps(change,indent=2)+'''</pre><p>La reproducción nativa coincide con el resultado guardado a menos de 1e-10. Esta prueba usa nodos de referencia intencionadamente para aislar una causa. No demuestra convergencia de la malla independiente ni valida el método agrupado.</p>'''
    (folder/'report.html').write_text(html,encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
