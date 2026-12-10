"""Presentation of one saved run, independent of Qt and VTK."""
from pathlib import Path
import base64
import hashlib
import html
import json
import tomllib
from core.analysis_results import result_tables, display_value

PROJECT_TITLE = ('Desarrollo de un marco CAD paramétrico y evaluación aerodinámica '
                 'mediante métodos de paneles para la optimización multidisciplinaria '
                 'de configuraciones alares')


def render_overview(case):
    esc=lambda v:html.escape(str(v),quote=True)
    if case is None:
        return '<h2>'+esc(PROJECT_TITLE)+'</h2><p>Select a completed simulation to display its results.</p>'
    case=Path(case).resolve();file=case/'results/coefficients.toml'
    if not file.exists():
        return '<h2>'+esc(PROJECT_TITLE)+'</h2><p>No saved results for this case.</p><p>'+esc(case)+'</p>'
    data=tomllib.loads(file.read_text(encoding='utf-8'))
    results,conditions=result_tables(data)
    content='<!doctype html><meta charset="utf-8"><style>body{font-family:serif;font-size:11pt;color:#16304a;margin:24px}h1{font-size:16pt}h2{font-size:13pt}table{border-collapse:collapse;width:100%}td,th{padding:8px;border-bottom:1px solid #dce3ec;text-align:left}img{max-width:100%;height:auto}</style>'
    content+='<h1>'+esc(PROJECT_TITLE)+'</h1><h2>WingCAD · Results overview</h2>'
    content+='<p><b>Saved case:</b> '+esc(case.name)+'<br>'+esc(case)+'</p>'
    content+='<p>Values describe this saved simulation. New geometry or flow settings take effect after a new calculation.</p>'
    key_specs=[('CL','CL · pressure'),('CD_inviscid','CD · pressure, inviscid'),('CL_wake','CL · wake'),('CD_trefftz','CD · Trefftz, rigid wake')]
    content+='<table><tr>'+''.join('<th>'+esc(label)+'</th>' for k,label in key_specs if k in data)+'</tr><tr>'+''.join('<td><b>'+esc(display_value(data[k]))+'</b></td>' for k,label in key_specs if k in data)+'</tr></table>'
    for title,rows in [('Simulation conditions and mesh',conditions),('Computed results',results)]:
        content+='<h2>'+title+'</h2><table><tr><th>Quantity</th><th>Value</th><th>Unit</th></tr>'
        content+=''.join('<tr>'+''.join('<td>'+esc(v)+'</td>' for v in (label,display_value(value),unit))+'</tr>' for label,value,unit in rows)+'</table>'
    plots=case/'results/plots';manifest=plots/'manifest.json'
    valid=False
    if manifest.exists():
        meta=json.loads(manifest.read_text(encoding='utf-8'))
        valid=(meta.get('coefficients_sha256')==hashlib.sha256(file.read_bytes()).hexdigest()
               and Path(meta.get('run','')).resolve()==case)
        mesh=case/'results/wing_C.vtk'
        valid=valid and mesh.is_file() and meta.get('source_sha256')==hashlib.sha256(mesh.read_bytes()).hexdigest()
    content+='<h2>Plots</h2>'
    if valid:
        for title,name in [('Chordwise pressure','pressure.png'),('Pressure difference','delta_pressure.png'),('Spanwise pressure loads','span_loading.png')]:
            p=plots/name
            if p.exists():
                payload=base64.b64encode(p.read_bytes()).decode('ascii')
                content+=f'<h3>{title}</h3><img width="760" src="data:image/png;base64,{payload}">'
    else:
        content+='<p>Use View plots to generate plots for this saved run. Plot availability depends on the aircraft layout.</p>'
    return content
