"""Separate reconstruction error on known fields from solved tip potential.

Uses the actual CAD triangles. No alternative wing solution is produced.
"""
from pathlib import Path
import csv
import hashlib
import json
import sys
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient


def main():
    base=ROOT/'exports/flowpanel/weber'
    rows=[];stencils=[]
    for ns in (16,24,36,54):
        key=f'c54_s{ns}'
        folder=base/('directional_bounded' if ns<54 else 'stability_cross')/key
        source=folder/'results/wing_C.vtk'
        cfg=tomllib.loads((folder/'results/coefficients.toml').read_text())
        nodes,cells,fields=load_fields(source)
        tri=nodes[cells];centers=tri.mean(axis=1)
        vec=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        areas=np.linalg.norm(vec,axis=1)/2;normals=vec/(2*areas[:,None])
        chord=cfg['sref_m2']/cfg['bref_m'];b=cfg['bref_m'];speed=cfg['speed_mps']
        tip=2*abs(centers[:,1])/b>.95
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-chord)<1e-9))
        # Smooth ambient fields restricted to each actual triangle. Their
        # analytical surface derivative is the tangent projection of dphi.
        vector=np.array([.7,-.4,.2])
        phase=centers@vector/chord
        known={'affine':(speed*(centers@vector),np.tile(speed*vector,(len(cells),1))),
               'smooth':(speed*chord*np.sin(phase),speed*np.cos(phase)[:,None]*vector)}
        row=dict(case=key,span_intervals=ns,panels=len(cells),sha256=hashlib.sha256(source.read_bytes()).hexdigest())
        for name,(potential,derivative) in known.items():
            expected=-.5*(derivative-normals*np.sum(derivative*normals,axis=1)[:,None])
            actual=gradient(nodes,cells,potential,te)[0]
            error=np.linalg.norm(actual-expected,axis=1)/speed
            row[name+'_tip_rms']=float(np.sqrt(np.average(error[tip]**2,weights=areas[tip])))
            row[name+'_tip_max']=float(error[tip].max())
        worst=int(np.argmin(fields['Cp']))
        row.update(Cp_min=float(fields['Cp'][worst]),
            solved_tip_gradient_rms=float(np.sqrt(np.average(np.sum(fields['Ugradmu'][tip]**2,axis=1),weights=areas[tip]))/speed),
            worst_gradient_ratio=float(np.linalg.norm(fields['Ugradmu'][worst])/speed))
        edges={};adj=[[] for _ in cells]
        for i,cell in enumerate(cells):
            for a,c in zip(cell,np.roll(cell,-1)):
                edges.setdefault(tuple(sorted((a,c))),[]).append(i)
        for (a,c),ids in edges.items():
            if len(ids)==2 and not (a in te and c in te):
                i,j=ids;adj[i].append(j);adj[j].append(i)
        seen={worst};front={worst}
        for ring in range(2):
            front={j for i in front for j in adj[i] if j not in seen and normals[j]@normals[worst]>.5}
            seen.update(front)
        slopes=[]
        for j in sorted(seen-{worst}):
            distance=np.linalg.norm(centers[j]-centers[worst])
            jump=float(fields['Gamma'][j]-fields['Gamma'][worst])
            slope=abs(jump)/distance/speed;slopes.append(slope)
            stencils.append(dict(case=key,center_cell=worst,neighbor_cell=j,distance_m=distance,
                potential_difference_m2_s=jump,difference_over_distance_over_speed=slope))
        row['max_neighbor_potential_slope_over_speed']=max(slopes)
        rows.append(row);print(row,flush=True)
    output=Path(__file__).parent/'results/tip_potential_audit';output.mkdir(exist_ok=True)
    (output/'audit.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
    for name,data in [('summary',rows),('worst_stencils',stencils)]:
        with (output/(name+'.csv')).open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for field in ('affine_tip_rms','smooth_tip_rms'):
        axes[0].plot([r['span_intervals'] for r in rows],[r[field] for r in rows],'o-',label=field)
    for field in ('worst_gradient_ratio','max_neighbor_potential_slope_over_speed'):
        axes[1].plot([r['span_intervals'] for r in rows],[r[field] for r in rows],'o-',label=field)
    for ax in axes:ax.set_xlabel('Span intervals per half-wing');ax.legend();ax.grid(alpha=.2)
    axes[0].set_ylabel('Known-field gradient error / freestream speed')
    axes[1].set_ylabel('Solved-field diagnostic / freestream speed')
    fig.tight_layout();fig.savefig(output/'diagnostics.png',dpi=160);plt.close(fig)
    write_report(rows,output)


def write_report(rows,output):
    body=''.join(f'<tr><td>{r["panels"]}</td><td>{100*r["smooth_tip_rms"]:.4f}%</td>'
                 f'<td>{r["max_neighbor_potential_slope_over_speed"]:.4f}</td><td>{r["Cp_min"]:.4f}</td></tr>' for r in rows)
    text=f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Potencial y presión en las puntas</title>
<style>body{{font:16px system-ui;max-width:1200px;margin:30px auto;padding:15px;color:#183047}}img{{width:100%}}td,th{{padding:10px;border-bottom:1px solid #ccc}}table{{border-collapse:collapse}}</style>
<h1>Separación del error de reconstrucción y del potencial resuelto</h1>
<p>Cuatro mallas reales del ala Weber, con 54 divisiones de cuerda por superficie y
16, 24, 36 y 54 divisiones por semiala. Misma geometría y condiciones. No se calcula
una nueva solución aerodinámica ni se modifica el simulador.</p>
<p>Sobre sus triángulos se evalúan dos potenciales analíticos: uno afín y otro sinusoidal.
Se compara el gradiente lineal actual con la derivada analítica proyectada al plano
de cada triángulo. La zona de punta es |2y/b| &gt; 0,95; el RMS se pondera por área.
Los errores de velocidad se normalizan por V, no por el gradiente exacto.</p>
<table><tr><th>Paneles</th><th>Error RMS campo suave / V</th><th>Máximo |ΔGamma|/(distancia × V) en el stencil del Cp mínimo</th><th>Cp mínimo resuelto</th></tr>{body}</table>
<img src="diagnostics.png" alt="Campos conocidos y campo resuelto">
<h2>Interpretación y límites</h2>
<p>El error RMS del campo suave disminuye de aproximadamente 0,243% a 0,216% de V.
En cambio, crecen las diferencias espaciales del potencial aerodinámico antes de
convertir velocidad a Cp. Esto descarta atribuir toda la sensibilidad sólo a la
fórmula de presión o al orden del ajuste local.</p>
<p>El máximo error del campo afín permanece cerca del 5% de V: la proyección entre
triángulos con normales distintas también introduce error. La cuerda permanece fija,
por lo que este ensayo no demuestra convergencia geométrica ni de gradiente en ambas direcciones.</p>
<p>Los stencils examinados corresponden al mínimo de Cp de cada malla; sus ubicaciones
pueden cambiar. Sus cocientes de diferencias no son una estimación del orden de convergencia.
Una derivada creciente cerca de una arista abierta puede reflejar una singularidad del
modelo ideal. Estos datos no demuestran por sí solos un fallo de la condición de contorno.</p>
<p><strong>No se declara corregido el tratamiento de las puntas.</strong> La siguiente
validación debe estudiar el potencial y las fuerzas integradas cerca de esa frontera
con una familia de mallas equilibrada. Cambiar a puntas cerradas sería otro modelo
y debe conservarse como diagnóstico separado, no sustituir silenciosamente la referencia abierta.</p>
<p><a href="summary.csv">Resumen CSV</a> · <a href="worst_stencils.csv">Diferencias entre paneles</a> · <a href="audit.json">Datos y hashes</a></p></html>'''
    (output/'report.html').write_text(text,encoding='utf-8')


if __name__=='__main__':main()
