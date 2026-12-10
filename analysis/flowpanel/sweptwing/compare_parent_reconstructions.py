"""Apply the existing fixed projected-point criteria to both reconstructions."""
from pathlib import Path
import sys
import json
import csv
import tomllib
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    base,output=map(Path,sys.argv[1:3]);output.mkdir(exist_ok=False)
    names=['c24_s16','c36_s24','c54_s36','c81_s54','c122_s81']
    methods=['legacy','quadratic_candidate']
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    masks={'all':np.ones(x.shape,dtype=bool),'leading_edge':x<=.05,'trailing_edge':x>=.95,
           'root':eta<=.1,'tip':eta>=.9,
           'interior':(x>.05)&(x<.95)&(eta>.1)&(eta<.9)}
    fields={}; coefficients={}; heights={}; provenance={}
    for name in names:
        folder=base/name
        audit=json.loads((folder/'audit.json').read_text())
        coefficients[name]={r['method']:r for r in audit['records']}
        saved=base.parent/'parent_panel_control'/name
        original=tomllib.loads((saved/'audit.toml').read_text())
        source=Path(original['source'])
        for filename,digest in original.get('source_hashes',{}).items():
            assert hashlib.sha256((source/filename).read_bytes()).hexdigest()==digest
        nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
        cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
        tri=nodes[cells];centers=tri.mean(axis=1)
        selected=[];zs=[]
        for upper in (True,False):
            mask=(centers[:,1]>0)&((centers[:,2]>=0)==upper)
            ids=sample_panels(tri[mask],np.flatnonzero(mask),x,eta)
            assert np.isfinite(ids).all()
            ids=ids.astype(int);selected.append(ids)
            t=tri[ids];a=t[...,0,:];e=t[...,1,:]-a;f=t[...,2,:]-a
            px=x*.49784+eta*2.4892/2;py=eta*2.4892/2
            det=e[...,0]*f[...,1]-e[...,1]*f[...,0]
            u=((px-a[...,0])*f[...,1]-(py-a[...,1])*f[...,0])/det
            v=(e[...,0]*(py-a[...,1])-e[...,1]*(px-a[...,0]))/det
            zs.append(a[...,2]+u*e[...,2]+v*f[...,2])
        heights[name]=np.array(zs)
        for method in methods:
            file=folder/f'{method}_cp.csv';cp=np.repeat(np.loadtxt(file,delimiter=','),2)
            fields[name,method]=np.array([cp[ids] for ids in selected])
            provenance[str(file)]=hashlib.sha256(file.read_bytes()).hexdigest()
        print('Sampled '+name,flush=True)
    rows=[];regional=[]
    for method in methods:
        for old,new in zip(names,names[1:]):
            difference=fields[new,method]-fields[old,method]
            prev=coefficients[old][method];current=coefficients[new][method]
            cl=100*abs(current['CL']/prev['CL']-1);cd=100*abs(current['CD']/prev['CD']-1)
            rms=float(np.sqrt(np.mean(difference**2)));p95=float(np.quantile(np.abs(difference),.95))
            row=dict(method=method,old=old,new=new,CL_percent=cl,CD_percent=cd,Cp_RMS=rms,Cp_p95=p95,
                     passed=bool(cl<=1 and cd<=5 and rms<=.02 and p95<=.05),
                     maximum_surface_z_difference_m=float(np.max(np.abs(heights[new]-heights[old]))))
            rows.append(row)
            for region,mask in masks.items():
                d=difference[:,mask]
                regional.append(dict(method=method,old=old,new=new,region=region,points=d.size,
                    Cp_RMS=float(np.sqrt(np.mean(d*d))),Cp_p95=float(np.quantile(np.abs(d),.95)),Cp_max=float(np.max(np.abs(d)))))
    acceptance={m:all(r['passed'] for r in [r for r in rows if r['method']==m][-2:]) for m in methods}
    for filename,data in [('mesh_changes.csv',rows),('regional_changes.csv',regional)]:
        with (output/filename).open('w',newline='',encoding='utf-8') as stream:
            w=csv.DictWriter(stream,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    for m in methods:
        rs=[r for r in rows if r['method']==m]
        for ax,key,limit in zip(axes,['Cp_RMS','Cp_p95'],[.02,.05]):
            ax.plot(range(1,5),[r[key] for r in rs],'o-',label=m)
            ax.set(xlabel='Successive mesh pair',ylabel=key);ax.grid(True,alpha=.3)
    for ax,limit in zip(axes,[.02,.05]):ax.axhline(limit,color='black',ls='--',label='Existing limit');ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(output/'pressure_changes.png',dpi=160);plt.close(fig)
    table=''.join(f"<tr><td>{r['method']}</td><td>{r['old']} → {r['new']}</td><td>{r['CL_percent']:.5g}</td><td>{r['CD_percent']:.5g}</td><td>{r['Cp_RMS']:.6g}</td><td>{r['Cp_p95']:.6g}</td><td>{r['passed']}</td></tr>" for r in rows)
    rtable=''.join(f"<tr><td>{r['method']}</td><td>{r['region']}</td><td>{r['Cp_RMS']:.6g}</td><td>{r['Cp_p95']:.6g}</td><td>{r['Cp_max']:.6g}</td></tr>" for r in regional if r['new']==names[-1])
    maxz=max(r['maximum_surface_z_difference_m'] for r in rows)
    summary=dict(criteria=dict(CL_percent=1,CD_percent=5,Cp_RMS=.02,Cp_p95=.05,consecutive_pairs=2),
        acceptance=acceptance,pairs=rows,regions=regional,inputs_sha256=provenance,
        scope='Same x/c and 2y/b, ray-projected to each faceted surface; not identical 3D heights. Two right-wing surfaces, 6050 points; cellwise Cp without smoothing.')
    (output/'audit.json').write_text(json.dumps(summary,indent=2))
    (output/'report.html').write_text(f'''<!doctype html><html lang="es"><meta charset="utf-8">
    <title>Comparación de reconstrucciones</title><style>body{{font:18px system-ui;max-width:1300px;margin:40px auto}}img{{max-width:100%}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}</style>
    <h1>Reconstrucción original y cuadrática: refinamiento conjunto</h1>
    <p>Criterios existentes: ΔCL ≤ 1 %, ΔCD ≤ 5 %, RMS ΔCp ≤ 0,02, p95 |ΔCp| ≤ 0,05; dos pares consecutivos finales.</p>
    <p>Resultado del criterio: original={acceptance['legacy']}, candidato={acceptance['quadratic_candidate']}.</p>
    <img src="pressure_changes.png" alt="Diferencias de Cp entre mallas">
    <table><tr><th>Método</th><th>Par</th><th>ΔCL %</th><th>ΔCD %</th><th>RMS ΔCp</th><th>p95 |ΔCp|</th><th>Cumple</th></tr>{table}</table>
    <h2>Último par por región</h2><table><tr><th>Método</th><th>Región</th><th>RMS ΔCp</th><th>p95 |ΔCp|</th><th>Máximo |ΔCp|</th></tr>{rtable}</table>
    <p>6.050 puntos en las superficies superior e inferior de la semiala derecha, mismo x/c∈[0,01;0,99] y 2y/b∈[0,05;0,95].
    Se proyectan sobre cada superficie facetada: la altura z puede variar; máxima diferencia entre mallas sucesivas {maxz:.6g} m.
    Cp constante por panel, sin suavizado. Bandas regionales: x/c≤0,05, x/c≥0,95, η≤0,1, η≥0,9; interior excluye esas bandas.
    Las bandas se solapan. No se incluyen bordes exactos, raíz exacta ni extremo de punta.</p>
    <p>Superar este criterio mide estabilización de estas cantidades en estas mallas; no demuestra exactitud, convergencia asintótica ni acuerdo con FLOWPanel. No cambia el ejecutable.</p>
    <a href="mesh_changes.csv">Comparaciones CSV</a> · <a href="regional_changes.csv">Regiones CSV</a></html>''',encoding='utf-8')
    print(json.dumps(dict(acceptance=acceptance,pairs=rows),indent=2))


if __name__=='__main__':main()
