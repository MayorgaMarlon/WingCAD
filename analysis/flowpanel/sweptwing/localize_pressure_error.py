"""Locate unchanged interior Cp errors and paired-triangle oscillations."""
from pathlib import Path
import json
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,B,C
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def main():
    base=ROOT/'exports/flowpanel/weber'
    output=Path(__file__).parent/'results/interior_pressure_diagnostic';output.mkdir(parents=True,exist_ok=True)
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    audit={}; fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True,sharey=True)
    for col,(geometry,study,sub) in enumerate([('WingCAD','cad_official_method','results'),('Official','official_refinement','')]):
        samples={};pairs={}
        for level in ('coarse','medium','fine'):
            tri,cp,_=read_vtk(base/study/level/sub/'wing_R.vtk');centers=tri.mean(axis=1)
            values=[]
            for sign in (1,-1):
                mask=centers[:,2]*sign>0
                values.append(sample_panels(tri[mask],cp[mask],x,eta))
            samples[level]=np.array(values)
            pair_centers=centers.reshape(-1,2,3).mean(axis=1)
            xc=(pair_centers[:,0]-pair_centers[:,1])/C;et=2*pair_centers[:,1]/B
            mask=(xc>=.01)&(xc<=.99)&(et>=.05)&(et<=.95)
            jump=abs(np.diff(cp.reshape(-1,2),axis=1).ravel())[mask]
            separation=np.linalg.norm(np.diff(centers.reshape(-1,2,3),axis=1),axis=2).ravel()[mask]
            pairs[level]=dict(median_jump=float(np.median(jump)),p95_jump=float(np.quantile(jump,.95)),
                              rms_jump=float(np.sqrt(np.mean(jump**2))),median_center_separation_m=float(np.median(separation)))
        delta=samples['fine']-samples['medium'];assert np.isfinite(delta).all()
        total=float(np.sum(delta**2));bands=[]
        for lo,hi in ((.01,.05),(.05,.2),(.2,.8),(.8,1.0)):
            mask=(x>=lo)&(x<hi)
            vals=delta[:,mask]
            bands.append(dict(x_min=lo,x_max=min(hi,.99),rms=float(np.sqrt(np.mean(vals**2))),
                              squared_error_share_percent=float(100*np.sum(vals**2)/total)))
        audit[geometry]=dict(interior_RMS=float(np.sqrt(np.mean(delta**2))),bands=bands,paired_triangle_differences=pairs,
                            note='Paired differences include real spatial variation; these statistics alone do not prove oscillations or their cause.')
        for row in range(2):
            plot=axes[row,col].pcolormesh(x,eta,delta[row],cmap='coolwarm',vmin=-.1,vmax=.1,shading='nearest')
            axes[row,col].set(title=f'{geometry}: '+('upper' if row==0 else 'lower'),xlabel='x/c',ylabel='2y/b')
            fig.colorbar(plot,ax=axes[row,col],label='Cp fine - medium (display ±0.1)')
    fig.tight_layout();fig.savefig(output/'pressure_error_map.png',dpi=170);plt.close(fig)
    (output/'audit.json').write_text(json.dumps(audit,indent=2))
    rows=''.join(f'<tr><td>{name}</td><td>{b["x_min"]}–{b["x_max"]}</td><td>{b["rms"]:.6f}</td><td>{b["squared_error_share_percent"]:.2f}%</td></tr>' for name,s in audit.items() for b in s['bands'])
    (output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Error interior de presión</title><style>body{{font:17px system-ui;max-width:1200px;margin:30px auto}}td,th{{padding:10px}}img{{width:100%}}</style>
<h1>Dónde cambia la presión al refinar</h1><p>Mismo dominio de aceptación y valores crudos. Las bandas sólo localizan el error; no se eliminan puntos ni se modifican los criterios. El límite ±0,1 es únicamente de color; los cálculos y el JSON conservan todos los valores.</p><img src="pressure_error_map.png" alt="Diferencia interior de presión"><table><tr><th>Geometría</th><th>Banda x/c</th><th>RMS</th><th>Fracción del error cuadrático total</th></tr>{rows}</table><p>Los saltos entre triángulos de una misma celda se guardan como diagnóstico; incluyen variación física espacial, no demuestran por sí solos oscilaciones numéricas.</p><a href="audit.json">Datos completos</a></html>''',encoding='utf-8')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':main()
