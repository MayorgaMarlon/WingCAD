"""Summarize the completed local-refinement control against its parent family."""
from pathlib import Path
import json
import hashlib

ROOT=Path(__file__).resolve().parents[3]


def main():
    base=ROOT/'exports/flowpanel/weber';out=Path(__file__).parent/'results/leading_edge_insert_control'
    out.mkdir(parents=True,exist_ok=True)
    rows=[];inputs=[]
    for study in ('uniform_span_arc','leading_edge_insert_control'):
        path=base/study/'comparison/convergence.json'
        result=json.loads(path.read_text())
        inputs.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        metrics=result['pairs'][-1]['metrics']
        qp=base/study/'fine'/('control_audit.json' if study.startswith('leading') else 'mesh_quality.json')
        quality=json.loads(qp.read_text());quality=quality.get('quality',quality)
        rows.append(dict(study=study,panels=result['cases']['fine']['panels'],**metrics,
            LE_aspect_max=quality['leading_edge']['aspect_max'],LE_quality_min=quality['leading_edge']['quality_min'],
            converged=result['engineering_convergence_passed']))
    regional=json.loads((Path(__file__).parent/'results/leading_edge_insert_regions/audit.json').read_text())
    original=json.loads((Path(__file__).parent/'results/regional_force_control/audit.json').read_text())
    parent=next(r for r in original['changes'] if r['study']=='uniform_span_arc' and r['pair']=='medium to fine')
    changed=regional['changes'][-1]
    summary=dict(comparison=rows,inputs=inputs,
        LE_interior_delta_CD_original=parent['delta_CD'][0][1],
        LE_interior_delta_CD_inserted=changed['delta_CD'][0][1],
        decision='Rejected: no convergence improvement. Local chord insertion also worsens triangle anisotropy; this does not prove which mechanism dominates.')
    (out/'audit.json').write_text(json.dumps(summary,indent=2))
    keys=list(rows[0]);table='<table><tr>'+''.join(f'<th>{k}</th>' for k in keys)+'</tr>'+''.join('<tr>'+''.join(
        f'<td>{r[k]:.7g}</td>' if isinstance(r[k],float) else f'<td>{r[k]}</td>' for k in keys)+'</tr>' for r in rows)+'</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Leading-edge refinement decision</title>'
        '<style>body{font:17px system-ui;margin:35px}td,th{padding:10px;border-bottom:1px solid #ccc}</style>'
        '<h1>Leading-edge insertion: completed evaluation</h1><p>'+summary['decision']+'</p>'+table+
        '<p>All coefficients integrate the full surface. Original limits remain CL 1%, CD 5%, Cp RMS 0.02 and p95 0.05, with two successive passing pairs.</p>'
        f'<p>Leading-edge interior contribution to the last delta CD: {parent["delta_CD"][0][1]:.9f} originally; {changed["delta_CD"][0][1]:.9f} after insertion.</p>'
        '<p><a href="../leading_edge_insert_regions/report.html">Conservative regional force audit</a></p>',encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
