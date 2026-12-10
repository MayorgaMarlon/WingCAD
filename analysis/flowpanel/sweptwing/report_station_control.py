"""Report the independently varied node distributions with a shared solver."""
import json
import sys
from pathlib import Path
from report_profile_swap import read_variant


def main():
    profile,folder=map(Path,sys.argv[1:])
    rows=[]
    cases=[('Tutorial',profile/'native'),('CAD, estaciones tutorial',profile/'cad_profile')]
    cases += [(name,folder/name) for name in ('span_uniform','chord_bounded_arc','both')]
    for name,path in cases:
        cfg,d=read_variant(path)
        rows.append(dict(case=name,CL_pressure=cfg['CL'],CD_pressure=cfg['CD_inviscid'],
                         CL_wake=d['CL_wake'],CD_trefftz=d['CD_trefftz']))
    baseline=rows[1]
    changes=[dict(case=r['case'],**{k:100*(r[k]/baseline[k]-1) for k in r if k!='case'}) for r in rows[2:]]
    result=dict(rows=rows,percent_changes_vs_CAD_tutorial_stations=changes,
                scope='2880 triangles; fixed CAD profile and native triangular method; distribution-only controls, not convergence.')
    (folder/'comparison.json').write_text(json.dumps(result,indent=2))
    table=''.join('<tr><td>'+r['case']+'</td>'+''.join(f'<td>{r[k]:.9f}</td>' for k in r if k!='case')+'</tr>' for r in rows)
    (folder/'report.html').write_text('''<!doctype html><meta charset="utf-8"><style>body{font:17px Arial;max-width:1100px;margin:40px auto;color:#16304a}td,th{padding:12px;border-bottom:1px solid #ddd}table{border-collapse:collapse}</style><h1>Aislamiento de geometría y distribución de paneles</h1><p>2880 triángulos. Se conserva el método triangular nativo, la presión nativa, la raíz dividida y las condiciones. Después de sustituir el perfil por el CAD real se cambia una distribución cada vez.</p><table><tr><th>Caso</th><th>CL presión</th><th>CD presión</th><th>CL estela</th><th>CD Trefftz</th></tr>'''+table+'''</table><p>span_uniform: cambia solo la envergadura. chord_bounded_arc: cambia solo la cuerda, muestreando el contorno CAD por longitud de arco. both: ambos cambios. Este control no usa paneles agrupados.</p><h2>Cambios porcentuales respecto al CAD con estaciones del tutorial</h2><pre>'''+json.dumps(changes,indent=2)+'''</pre><p>No demuestra convergencia ni justifica copiar los nodos del tutorial en la malla independiente. Localiza sensibilidad que debe verificarse con refinamiento.</p>''',encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
