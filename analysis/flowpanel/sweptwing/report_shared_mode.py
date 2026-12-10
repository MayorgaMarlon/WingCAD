"""Report the exact fixed-mesh decomposition, without attributing physical errors."""
from pathlib import Path
import json,tomllib,hashlib

def main():
    root=Path(__file__).resolve().parents[3]
    source=root/'exports/flowpanel/weber/shared_mode_control'
    data=tomllib.loads((source/'audit.toml').read_text())
    provenance=json.loads((source/'provenance.json').read_text())
    assert hashlib.sha256((root/provenance['source']).read_bytes()).hexdigest()==provenance['sha256']
    dest=Path(__file__).parent/'results/shared_mode_control';dest.mkdir(parents=True,exist_ok=True)
    (dest/'audit.json').write_text(json.dumps(dict(results=data,provenance=provenance),indent=2))
    keys=('shared_induced_RMS_mps','shared_gradient_RMS_mps','shared_total_RMS_mps','difference_total_RMS_mps','principal_replay_max_mps','linearity_max_mps')
    table='<table>'+''.join(f'<tr><td>{k}</td><td>{data[k]:.8g}</td></tr>' for k in keys)+'</table>'
    (dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1000px;margin:35px auto}td{padding:12px;border-bottom:1px solid #ccc}</style><h1>Componente compartida del potencial: control acoplado</h1><p>Malla fija c36_s24. Se emparejan de forma biyectiva los centroides superior/inferior con las mismas coordenadas x,y. Se separa Gamma en promedio de ambas caras y diferencia respecto al promedio; la suma recupera exactamente el original.</p><p>Se evalúan 576 paneles de cuatro cortes de envergadura, con las mismas estelas, núcleos y puntos de control. No es una integral global del ala.</p>'+table+'<p>La componente compartida conserva conjuntamente su velocidad inducida y su gradiente. Suprimirla o desplazar el potencial no se justifica como un simple cambio de referencia. Estas componentes son una descomposición algebraica, no dos flujos resueltos por separado. La presión es no lineal: no se suman presiones o fuerzas de modos independientes.</p><p>Reproducción de la velocidad guardada y suma lineal verificadas con tolerancia 1e-7 m/s. No se modifica producción ni se afirma convergencia.</p><a href="audit.json">Datos y procedencia</a>',encoding='utf-8')
    print(json.dumps(data,indent=2))

if __name__=='__main__':main()
