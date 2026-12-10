"""Collect fixed-threshold sensitivity experiments without selecting a winner."""
from pathlib import Path
import json


def main():
    base=Path(__file__).parent/'results'
    perturbation=json.loads((base/'gradient_sensitivity/perturbation.json').read_text())
    methods={f'conditioned_{n}':f'tip_conditioned_{n}' for n in (10,100,1000)}
    methods['native_topology']='tip_native_validation'
    rows=[]
    for method,folder in methods.items():
        data=json.loads((base/folder/'audit.json').read_text())
        last=data['pairs'][1];fine=data['cases']['fine']
        rows.append(dict(method=method,CL=fine['CL'],CD=fine['CD'],Cp_min=fine['Cp_min'],
            CL_change_percent=last['CL_relative_percent'],CD_change_percent=last['CD_relative_percent'],
            simultaneous_passed=data['simultaneous_passed'],all_pairs_passed=data['all_held_out_pairs_passed'],report=f'../{folder}/report.html'))
    output=base/'gradient_sensitivity'
    (output/'summary.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
    table=''.join(f'<tr><td><a href="{r["report"]}">{r["method"]}</a></td><td>{r["CL"]:.6f}</td><td>{r["CD"]:.6f}</td>'
        f'<td>{r["CL_change_percent"]:.3f}%</td><td>{r["CD_change_percent"]:.3f}%</td><td>{r["all_pairs_passed"]}</td></tr>' for r in rows)
    noise=''.join(f'<tr><td>{r["method"]}</td><td>{r["rms_delta_velocity_over_speed"]:.7g}</td><td>{r["max_delta_velocity_over_speed"]:.7g}</td></tr>' for r in perturbation['results'])
    html=f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Control de sensibilidad numérica</title>
<style>body{{font:16px system-ui;max-width:1200px;margin:30px auto;padding:15px;color:#183047}}td,th{{padding:9px;border-bottom:1px solid #ccc}}table{{border-collapse:collapse}}</style>
<h1>Control de sensibilidad y contraste del gradiente nativo</h1>
<p>La reconstrucción tridimensional se estabiliza descartando direcciones singulares
con valor relativo inferior a 1/K. Se examinan K=10, 100 y 1000, sin ajustar K a los
coeficientes publicados. Truncar direcciones limita el condicionamiento retenido,
pero introduce sesgo; no garantiza precisión ni convergencia aerodinámica.</p>
<h2>Perturbación del potencial</h2><p>Misma malla de 6144 paneles, misma semilla y ruido
RMS de 10⁻⁶ Vc para todos los métodos. La tabla muestra cambios de velocidad / V.
Se comprueba también la linealidad de la respuesta. Es un ensayo de sensibilidad,
no una incertidumbre física ni un estudio de convergencia.</p>
<table><tr><th>Método</th><th>RMS ΔU/V</th><th>Máximo ΔU/V</th></tr>{noise}</table>
<p>El condicionamiento del método original usa columnas escaladas; no debe compararse
directamente con el del ajuste tridimensional. La perturbación usa los mismos datos
y unidades y proporciona una comparación directa para este ensayo concreto.</p>
<h2>Validación sobre nueve soluciones guardadas</h2>
<p>Se conservan malla, circulación, velocidad principal, estela, promedio de Cp en pares
reales del borde de salida y criterios de validación. native_topology usa el gradiente
híbrido instalado de FLOWPanel y selecciona por conectividad los paneles del borde de
salida. Se verifica previamente que el potencial guardado reproduzca el gradiente original.</p>
<p>CL y CD corresponden a la malla fina de 31104 paneles; los cambios son respecto a
la malla media. La aprobación considera todas las parejas, no sólo la última.</p>
<table><tr><th>Método</th><th>CL fino</th><th>CD fino</th><th>ΔCL</th><th>ΔCD</th><th>Todas las parejas cumplen</th></tr>{table}</table>
<p>Ninguna variante se activa automáticamente en WingCAD. Los informes individuales
conservan resultados completos, fallos, condiciones e identificadores de las entradas.</p>
<p><a href="perturbation.json">Perturbación y procedencia</a> · <a href="summary.json">Resumen de validación</a></p></html>'''
    (output/'report.html').write_text(html,encoding='utf-8')


if __name__=='__main__':main()
