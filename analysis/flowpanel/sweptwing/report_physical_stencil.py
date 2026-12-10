"""Compare the completed stencil experiment to its frozen baseline."""
from pathlib import Path
import json
import hashlib

def main():
    root=Path(__file__).resolve().parents[3]
    results=Path(__file__).parent/'results'
    dest=results/'physical_stencil_control'
    candidate=json.loads((dest/'audit.json').read_text())
    known={r['case']:r for r in json.loads((results/'frozen_stage_control/audit.json').read_text())['cases']}
    baseline=json.loads((results/'ls_directional_control/audit.json').read_text())
    provenance=json.loads((dest/'provenance.json').read_text())
    for path,sha in provenance['frozen_inputs'].items():
        assert hashlib.sha256((root/path).read_bytes()).hexdigest()==sha,path
    assert hashlib.sha256(Path(__file__).with_name('physical_stencil_control.py').read_bytes()).hexdigest()==provenance['experiment_sha256']
    table='<table><tr><th>Malla</th><th>Error conocido original</th><th>Error variante</th></tr>'
    for name,row in candidate['cases'].items():
        old=known[name]['gradient_errors']['z']['interior']['RMS']
        new=row['known']['z']['interior_RMS']
        table+=f'<tr><td>{name}</td><td>{old:.7f}</td><td>{new:.7f}</td></tr>'
    table+='</table>'
    pairs='<table><tr><th>Refinamiento</th><th>CD original %</th><th>CD variante %</th><th>Cp RMS original</th><th>Cp RMS variante</th><th>Cumple todo</th></tr>'
    for row in candidate['pairs']:
        old=next(p for p in baseline['pairs'] if p['pair']==row['old']+' -> '+row['new'])
        pairs+=f'<tr><td>{row["old"]} → {row["new"]}</td><td>{old["CD_percent"]:.3f}</td><td>{row["CD_percent"]:.3f}</td><td>{old["Cp_RMS"]:.6f}</td><td>{row["Cp_RMS"]:.6f}</td><td>{row["passed"]}</td></tr>'
    pairs+='</table>'
    (dest/'comparison.html').write_text('<!doctype html><html lang="es"><meta charset="utf-8"><title>Control de vecinos: resultado</title><style>body{font:17px system-ui;max-width:1200px;margin:35px auto}td,th{padding:12px;border-bottom:1px solid #ccc}</style><h1>Variante descartada: selección de vecinos por distancia</h1><p>Mismas cinco mallas, potencial y velocidad principal. Hasta 12 vecinos conectados dentro de cuatro anillos; no se cruza el borde de salida. No se cambió producción.</p><h2>Campo conocido 1+z: RMS del gradiente interior</h2>'+table+'<p>El error aumenta en las cinco mallas. La mejora de una secuencia de refinamiento no compensa esta pérdida de precisión.</p><h2>Presiones del ala: comparación sin suavizar</h2>'+pairs+'<p>Límites originales: CL 1%, CD 5%, Cp RMS 0,02 y p95 0,05. Ningún par cumple todos. Los porcentajes son cambios absolutos entre resoluciones, no errores frente a la solución exacta.</p><p>Pasaron los controles de campo constante, gradiente afín plano, tangencia y bloqueo de un salto a través del borde excluido. Las huellas de los datos y código congelados permanecen idénticas. Estos controles no bastan para validar la variante en el ala curva.</p><p>No se ha demostrado una solución al problema de convergencia ni que la reconstrucción explique por sí sola la variación aerodinámica.</p><a href="audit.json">Datos del experimento</a></html>',encoding='utf-8')
    print('Frozen hashes verified; comparison written. Candidate rejected.')

if __name__=='__main__':main()
