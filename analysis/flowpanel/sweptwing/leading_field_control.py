"""Common exterior targets on the five native directional meshes."""
from pathlib import Path
import sys,json,hashlib,shutil,tomllib,csv
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare import B,C

def prepare(out):
    out.mkdir(exist_ok=False);base=ROOT/'exports/flowpanel/weber'
    folders={n:base/'native_directional_control'/n/'results' for n in ('c24_s24','c54_s24','c36_s16','c36_s36')}
    folders['c36_s24']=base/'cad_official_method/medium/results'
    xx,ee=np.meshgrid([.005,.01,.02,.04,.1,.3],[.15,.35,.55,.75])
    xy=np.column_stack((xx.ravel()*C+ee.ravel()*B/2,ee.ravel()*B/2));heights=[];hashes={}
    for name,folder in folders.items():
        dest=out/name;dest.mkdir();shutil.copyfile(folder/'coefficients.toml',dest/'case.toml')
        for side in ('L','R'):
            source=folder/f'wing_{side}.vtk';hashes[str(source.relative_to(ROOT))]=hashlib.sha256(source.read_bytes()).hexdigest()
            nodes,cells,fields=load_fields(source)
            for key,value in [('nodes',nodes),('cells',cells+1),('gamma',fields['Gamma']),('gradient',fields['Ugradmu'])]:
                np.savetxt(dest/f'{key}_{side}.csv',value,delimiter=',',fmt='%.17g')
            if side=='R':
                z=np.full((2,len(xy)),np.nan)
                for t in nodes[cells]:
                    mat=(t[1:,:2]-t[0,:2]).T
                    uv=np.linalg.solve(mat,(xy-t[0,:2]).T).T
                    mask=(uv.min(axis=1)>=-1e-10)&(uv.sum(axis=1)<=1+1e-10)
                    sideid=0 if t[:,2].mean()>0 else 1
                    z[sideid,mask]=t[0,2]+uv[mask]@(t[1:,2]-t[0,2])
                assert np.isfinite(z).all();heights.append(z)
    h=np.array(heights);envelope=np.array([h[:,0].max(axis=0),h[:,1].min(axis=0)])
    for k,d in enumerate([.1,.03,.01,.003,.001]):
        targets=np.concatenate([np.column_stack((xy,envelope[s]+(1 if s==0 else -1)*d*C)) for s in (0,1)])
        for z in h:
            assert np.all(targets[:len(xy),2]>z[0]) and np.all(targets[len(xy):,2]<z[1])
        np.savetxt(out/f'targets_{k}.csv',targets,delimiter=',')
    (out/'targets.json').write_text(json.dumps(dict(distances_over_c=[.1,.03,.01,.003,.001],
        x_over_c=xx.ravel().tolist(),eta=ee.ravel().tolist(),maximum_mesh_height_spread_m=float(np.max(np.ptp(h,axis=0))),
        inputs_sha256=hashes,note='Identical physical targets across meshes, vertical rays from common outer envelope. Distances are from envelope, not equal normal distances to every surface. Both surfaces, positive semispan.'),indent=2))
    print('Prepared 48 identical exterior targets at each of five distances; outside all five meshes.')

def report(out):
    meta=json.loads((out/'targets.json').read_text());rows=[]
    for direction,names in [('chord',['c24_s24','c36_s24','c54_s24']),('span',['c36_s16','c36_s24','c36_s36'])]:
        for old,new in zip(names,names[1:]):
            for k,d in enumerate(meta['distances_over_c']):
                a=np.loadtxt(out/old/f'velocity_{k}.csv',delimiter=',');b=np.loadtxt(out/new/f'velocity_{k}.csv',delimiter=',')
                mask=np.tile(np.array(meta['x_over_c'])<=.04,2)
                for region,m in [('leading',mask),('control',~mask)]:
                    diff=np.linalg.norm(b[m]-a[m],axis=1)
                    rows.append(dict(direction=direction,old=old,new=new,d_over_c=d,region=region,RMS_mps=float(np.sqrt(np.mean(diff**2))),max_mps=float(diff.max())))
    analytic=[]
    for folder in out.iterdir():
        if (folder/'analytic.toml').exists():analytic.extend(tomllib.loads((folder/'analytic.toml').read_text())['rows'])
    assert len(analytic)==20
    for name,data in [('exterior.csv',rows),('analytic.csv',analytic)]:
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    table=''.join(f"<tr><td>{r['direction']} {r['old']} → {r['new']}</td><td>{r['d_over_c']}</td><td>{r['RMS_mps']:.6g}</td></tr>" for r in rows if r['region']=='leading')
    at=''.join(f"<tr><td>{r['case']}</td><td>{r['side']}</td><td>{r['region']}</td><td>{r['RMS']:.6g}</td></tr>" for r in analytic)
    (out/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Leading-edge field control</title><style>body{font:18px system-ui;max-width:1200px;margin:40px auto}td,th{padding:8px;border-bottom:1px solid #ddd}</style>
    <h1>Borde de ataque: campo exterior y gradiente conocido</h1><p>Cinco soluciones nativas guardadas. Objetivos 3D idénticos y exteriores a todas las mallas.
    Rayos verticales desde una envolvente común; no son distancias normales iguales a cada superficie. Se suman ambas semialas y la estela.
    La corrección de esquinas no interviene en estos objetivos ni en el campo exterior.</p><table><tr><th>Par</th><th>d/c desde envolvente</th><th>RMS ΔU m/s, x/c≤0,04</th></tr>'''+table+'''</table>
    <h2>Derivada conocida</h2><p>Gamma=sin(x/c+0,37y/b). Gradiente exacto proyectado al plano de cada faceta, con convención −0,5 sign(CPoffset).
    Se prueba el operador nativo, sin resolver un nuevo problema aerodinámico. Errores RMS ponderados por área; raíz y punta excluidas (0,1&lt;|2y/b|&lt;0,9).</p>
    <table><tr><th>Caso</th><th>Semiala</th><th>Región</th><th>RMS error gradiente</th></tr>'''+at+'''</table><p>Las diferencias entre campos exteriores no son errores contra una solución exacta.
    No se calcula Cp exterior como sustituto del Cp superficial, ni se cambia el ejecutable.</p><a href="exterior.csv">Campo exterior CSV</a> · <a href="analytic.csv">Prueba analítica CSV</a></html>''',encoding='utf-8')
    print(json.dumps(dict(exterior=[r for r in rows if r['region']=='leading'],analytic=analytic),indent=2))

if __name__=='__main__':
    (prepare if sys.argv[1]=='prepare' else report)(Path(sys.argv[2]))
