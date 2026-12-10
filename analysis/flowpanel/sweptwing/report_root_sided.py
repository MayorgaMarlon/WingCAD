"""Compare the frozen baseline and one-sided root reconstructions."""
from pathlib import Path
import json
import sys
import numpy as np

baseline, candidate=map(Path,sys.argv[1:3])
rows=[]
for name in ('c24_s16','c36_s24','c54_s36','c81_s54','c122_s81'):
    np.testing.assert_array_equal(np.loadtxt(baseline/name/'principal.csv',delimiter=','),np.loadtxt(candidate/name/'principal.csv',delimiter=','))
    tests=[json.loads((p/name/'prescribed_field.json').read_text())['records'][1] for p in (baseline,candidate)]
    aero=[json.loads((p/name/'audit.json').read_text())['records'][1] for p in (baseline,candidate)]
    rows.append(dict(case=name,Cp_max_before=tests[0]['Cp_max_error'],Cp_max_after=tests[1]['Cp_max_error'],
        Cp_RMS_before=tests[0]['Cp_area_RMS'],Cp_RMS_after=tests[1]['Cp_area_RMS'],
        CD_before=aero[0]['CD'],CD_after=aero[1]['CD'],CL_before=aero[0]['CL'],CL_after=aero[1]['CL']))
passed=all(r['Cp_max_after']<r['Cp_max_before'] and r['Cp_RMS_after']<r['Cp_RMS_before'] for r in rows)
result=dict(passed=passed,cases=rows,decision='Retain same-half quadratic stencil as an experimental local correction. It does not explain the tutorial CD discrepancy. No production default change.',
    scope='Identical solved strengths and principal field. Principal is the baseline independent reconstruction, not a new direct solver replay. Only neighbor selection changes.')
(candidate/'comparison.json').write_text(json.dumps(result,indent=2))
table=''.join(f"<tr><td>{r['case']}</td><td>{r['Cp_max_before']:.6g}</td><td>{r['Cp_max_after']:.6g}</td><td>{r['CD_before']:.8f}</td><td>{r['CD_after']:.8f}</td></tr>" for r in rows)
(candidate/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}</style><h1>Vecinos de la misma semiala</h1><p>'+result['scope']+'</p><p>'+result['decision']+'</p><table><tr><th>Malla</th><th>Error máximo Cp antes</th><th>Después</th><th>CD ala antes</th><th>Después</th></tr>'+table+'</table>',encoding='utf-8')
print(json.dumps(result,indent=2))
