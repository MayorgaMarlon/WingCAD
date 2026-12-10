"""Equal-panel-count mesh-family control; no change of convergence limits."""
from pathlib import Path
import json
import hashlib
ROOT=Path(__file__).resolve().parents[3]


def main():
    base=ROOT/'exports/flowpanel/weber';out=Path(__file__).parent/'results/aspect_redistribution_control'
    out.mkdir(exist_ok=True,parents=True);rows=[];inputs=[];families={}
    for study in ('uniform_span_arc','aspect_redistribution_control'):
        path=base/study/'comparison/convergence.json';data=json.loads(path.read_text());families[study]=data
        inputs.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        for level in ('coarse','medium','fine'):
            cfg=data['cases'][level];q=json.loads((base/study/level/'mesh_quality.json').read_text())
            rows.append(dict(study=study,level=level,panels=cfg['panels'],CL=cfg['CL'],CD=cfg['CD_inviscid'],
                LE_aspect_max=q['leading_edge']['aspect_max'],all_aspect_max=q['all']['aspect_max'],
                maximum_gradient_condition=cfg['maximum_scaled_gradient_condition']))
    for level in ('coarse','medium','fine'):
        a,b=[d['cases'][level] for d in families.values()]
        for k in ('source_sha256','panels','speed_mps','aoa_deg','density_kg_m3','pressure_reconstruction',
                  'spacing','span_spacing','contour_metric','triangulation','connected_root','closed_tips'):
            assert a[k]==b[k],k
    summary=dict(cases=rows,refinement={k:v['pairs'] for k,v in families.items()},inputs=inputs,
        convergence={k:v['engineering_convergence_passed'] for k,v in families.items()},
        note='Same panel counts and physical CAD parameters, different sampling and faceting. Better triangle aspect is not sufficient evidence of aerodynamic convergence.')
    (out/'audit.json').write_text(json.dumps(summary,indent=2))
    def table(records):
        keys=list(records[0]);return '<table><tr>'+''.join(f'<th>{k}</th>' for k in keys)+'</tr>'+''.join('<tr>'+''.join(
            f'<td>{r[k]:.7g}</td>' if isinstance(r[k],float) else f'<td>{r[k]}</td>' for k in keys)+'</tr>' for r in records)+'</table>'
    html='<h1>Equal panel count: aspect redistribution control</h1><p>'+summary['note']+'</p>'+table(rows)
    for name,d in families.items():
        html+='<h2>'+name+'</h2>'+table([dict(pair=p['old']+' to '+p['new'],**p['metrics'],passed=p['passed']) for p in d['pairs']])
    html+='<p><a href="../aspect_redistribution_regions/report.html">Conservative regional forces</a></p>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Mesh aspect control</title><style>body{font:17px system-ui;margin:35px}td,th{padding:10px;border-bottom:1px solid #ccc}</style>'+html,encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
