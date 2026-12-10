"""Report manufactured-field derivative errors without aerodynamic fitting."""
from pathlib import Path
import csv
import shutil
import tomllib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    root=Path(__file__).resolve().parents[3]
    source=root/'exports/flowpanel/weber/structured_tangent_validation/affine.toml'
    output=Path(__file__).parent/'results/structured_affine_validation';output.mkdir(parents=True,exist_ok=True)
    data=tomllib.loads(source.read_text());rows=data['cases']
    shutil.copyfile(source,output/'affine.toml')
    quadratic_source=root/'exports/flowpanel/weber/structured_quadratic_validation/affine.toml'
    quadratic=tomllib.loads(quadratic_source.read_text())['cases']
    shutil.copyfile(quadratic_source,output/'quadratic.toml')
    qrows=''.join(f'<tr><td>{r["case"]}</td><td>{r["method"]}</td><td>{r["area_weighted_RMS"]:.6g}</td></tr>'
                  for r in quadratic if r['side']=='R' and r['case'].startswith('cad_') and r['region']=='all')
    with (output/'affine.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    fig,axes=plt.subplots(2,3,figsize=(13,8))
    methods=('native','constant_consistent','tangent_consistent')
    for col,axis in enumerate((1,2,3)):
        for row,region in enumerate(('changed_corners','other')):
            for method in methods:
                values=[next(r['area_weighted_RMS'] for r in rows if r['case']==f'cad_{level}' and r['side']=='R'
                             and r['axis']==axis and r['region']==region and r['method']==method)
                        for level in ('coarse','medium','fine')]
                axes[row,col].semilogy([3072,6912,15552],values,'o-',label=method)
            axes[row,col].set(title=f'Gamma={"xyz"[axis-1]}, {region}',xlabel='Total panels',ylabel='Derivative RMS error')
            axes[row,col].grid(alpha=.3);axes[row,col].legend(fontsize=7)
    fig.tight_layout();fig.savefig(output/'affine_errors.png',dpi=170);plt.close(fig)
    selected=[r for r in rows if r['case']=='cad_fine' and r['side']=='R' and r['region']=='changed_corners']
    table=''.join(f'<tr><td>{"xyz"[r["axis"]-1]}</td><td>{r["method"]}</td><td>{r["area_weighted_RMS"]:.6g}</td><td>{r["maximum_error"]:.6g}</td></tr>' for r in selected)
    (output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Validación de derivadas conocidas</title><style>body{{font:17px system-ui;max-width:1250px;margin:30px auto}}td,th{{padding:10px}}img{{width:100%}}</style>
<h1>Validación con potenciales x, y, z</h1><p>La derivada exacta es la proyección tangencial de cada dirección cartesiana, multiplicada por −0,5 sign(CPoffset), según la convención del solver. Se usa la malla real, sin ajustar presiones ni coeficientes aerodinámicos.</p>
<p>Se comparan el método nativo, la corrección de respuesta constante y una normalización geométrica de la respuesta tangencial. Esta última usa mínimos cuadrados locales donde la matriz tangencial es singular o su condición excede 100. Es experimental. La prueba afín comprueba coherencia, pero no es una validación independiente completa: la normalización se construye con respuestas a coordenadas lineales. Los campos curvos conservan una componente normal local que puede dejar error residual.</p>
<img src="affine_errors.png" alt="Errores de derivadas conocidas"><h2>Esquinas afectadas, semiala derecha CAD fina</h2><table><tr><th>Potencial</th><th>Método</th><th>RMS ponderado por área</th><th>Máximo</th></tr>{table}</table>
<h2>Campo cuadrático independiente</h2><p>Gamma=|r|²/(2b), con derivada ambiente r/b proyectada al plano de cada triángulo. Este campo no se utiliza para construir la normalización.</p><table><tr><th>Malla</th><th>Método</th><th>RMS de toda la semiala derecha</th></tr>{qrows}</table>
<p>La prueba aerodinámica de esta normalización empeoró el RMS de Cp de 0,02896 a 0,08557: no se habilita en producción. La prueba adicional de parche plano rotado ya terminó: ocho verificaciones aprobadas, con RMS cuadrático 0,040686 → 0,017702 → 0,008134 en las tres resoluciones. Se corrigieron dos expresiones del script de prueba; el límite de ejecución previo ya no bloqueó la repetición. Las pruebas lineales y cuadráticas sobre las seis mallas reales también terminaron.</p><p><a href="affine.csv">Resultados lineales CSV</a> · <a href="affine.toml">Datos lineales</a> · <a href="quadratic.toml">Datos cuadráticos</a></p></html>''',encoding='utf-8')
    for r in selected:print(r['axis'],r['method'],r['area_weighted_RMS'],r['maximum_error'])


if __name__=='__main__':main()
