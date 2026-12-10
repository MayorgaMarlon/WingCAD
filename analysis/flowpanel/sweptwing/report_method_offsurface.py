"""Headless field-comparison report; does not infer mesh convergence."""
from pathlib import Path
import sys
import tomllib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    folder = Path(sys.argv[1]).resolve()
    audit = tomllib.loads((folder / "offsurface.toml").read_text())
    records = audit['records']
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot([r['distance_over_chord'] for r in records],
            [r['rms_component_difference_mps'] for r in records], 'o-')
    ax.set(xlabel='Normal offset / chord', ylabel='Velocity component difference RMS (m/s)',
           title='Same WingCAD mesh: triangular vs parent-panel solution')
    ax.set_xscale('symlog', linthresh=.001)
    ax.grid(True, alpha=.3)
    fig.tight_layout()
    fig.savefig(folder / 'velocity_distance.png', dpi=160)
    plt.close(fig)
    rows = ''.join(f"<tr><td>{r['distance_over_chord']:g}</td>"
                   f"<td>{r['rms_component_difference_mps']:.8g}</td>"
                   f"<td>{r['maximum_component_difference_mps']:.8g}</td>"
                   f"<td>{r['equal_strength_maximum_difference_mps']:.3g}</td></tr>" for r in records)
    (folder / 'offsurface_report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Control de velocidad y distancia</title><style>body{{font:18px system-ui;max-width:1100px;margin:40px auto}}
    td,th{{padding:10px;border-bottom:1px solid #ddd;text-align:left}}img{{max-width:100%}}</style>
    <h1>Velocidad a distancias físicas idénticas</h1>
    <p>{audit['targets_per_distance']} puntos por distancia, misma malla de 4.608 triángulos.
    Se compara el campo inducido, sin añadir reconstrucción de gradiente ni calcular Cp fuera de la superficie.</p>
    <img src="velocity_distance.png" alt="Diferencia de velocidad según distancia">
    <table><tr><th>Distancia / cuerda</th><th>RMS componentes (m/s)</th><th>Máximo (m/s)</th>
    <th>Máximo con intensidades iguales (m/s)</th></tr>{rows}</table>
    <p>El control con intensidades iguales verifica que la representación del cuerpo y la estela no altera el campo.
    No demuestra exactitud aerodinámica ni convergencia. Se usa una sola malla.
    Los desplazamientos siguen las normales; no se certifica que cada punto esté fuera del sólido cerca de zonas cóncavas.</p>
    <p><a href="report.html">Comparación de fuerzas y coeficientes</a></p></html>''', encoding='utf-8')
    print(folder / 'offsurface_report.html')


if __name__ == '__main__':
    main()
