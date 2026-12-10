"""Held-out validation of one-sided quadratic gradients at open mesh edges.

Experimental postprocessing only; circulation, principal velocity and interior
reconstruction remain unchanged. No clipping or reference coefficient targets.
"""
from pathlib import Path
import hashlib
import argparse
import csv
import json
import sys
import tomllib
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--method',choices=('boundary_quadratic','ambient_affine','conditioned_ambient','native_topology'),default='boundary_quadratic')
    parser.add_argument('--condition-limit',type=float,default=100.)
    args=parser.parse_args();method=args.method
    base=ROOT/'exports/flowpanel/weber'
    paths={level:base/'chord_resolved'/level for level in ('coarse','medium','fine')}
    for nc in (36,54,72):
        for ns in (36,54):
            key=f'c{nc}_s{ns}'
            paths[key]=base/('directional_bounded' if nc<72 and ns==36 else 'stability_cross')/key
    criteria=json.loads((base/'chord_resolved/criteria.json').read_text())
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    results={};samples={}
    for key,folder in paths.items():
        cfg=tomllib.loads((folder/'results/coefficients.toml').read_text())
        source=folder/'results/wing_C.vtk'
        nodes,cells,f=load_fields(source)
        chord=cfg['sref_m2']/cfg['bref_m']
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-chord)<1e-9))
        stats={}
        if method=='native_topology':
            replay=base/'native_gradient_replay'/key
            provenance=json.loads((replay/'source.json').read_text())
            assert provenance['sha256']==hashlib.sha256(source.read_bytes()).hexdigest()
            grad=np.loadtxt(replay/'native_gradient.csv',delimiter=',')
            assert grad.shape==f['Ugradmu'].shape
            tri=nodes[cells];vectors=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
            areas=np.linalg.norm(vectors,axis=1)/2;normals=vectors/(2*areas[:,None])
            edges={}
            for i,cell in enumerate(cells):
                for a,b in zip(cell,np.roll(cell,-1)):
                    if a in te and b in te:edges.setdefault(tuple(sorted((a,b))),[]).append(i)
            wake=list(edges.values());assert all(len(pair)==2 for pair in wake)
            condition=None;stats.update(truncated_stencils=0,boundary_quadratic_cells=0)
        else:
            grad,normals,areas,wake,condition=gradient(nodes,cells,f['Gamma'],te,diagnostics=stats,condition_limit=args.condition_limit,**{method:True})
        velocity=f['U']-f['Ugradmu']+grad
        raw=1-np.sum(velocity**2,axis=1)/cfg['speed_mps']**2
        cp=raw.copy()
        for i,j in wake:cp[i]=cp[j]=(raw[i]+raw[j])/2
        assert len(wake)==cfg['wake_segments'] and np.isfinite(cp).all()
        alpha=np.deg2rad(cfg['aoa_deg']);drag=np.array([np.cos(alpha),0.,np.sin(alpha)])
        lift=np.cross(drag,[0,1,0])
        forces=-cp[:,None]*areas[:,None]*normals/cfg['sref_m2']
        tri=nodes[cells];centers=tri.mean(axis=1)
        values=[]
        for sign in (1,-1):
            mask=(centers[:,1]>0)&(centers[:,2]*sign>0)
            values.append(sample_panels(tri[mask],cp[mask],x,eta))
        samples[key]=np.array(values)
        assert np.isfinite(samples[key]).all()
        tip=2*abs(centers[:,1])/cfg['bref_m']>.95
        results[key]=dict(panels=len(cells),CL=float(forces.sum(axis=0)@lift),
            CD=float(forces.sum(axis=0)@drag),Cp_min=float(cp.min()),
            baseline_CL=cfg['CL'],baseline_CD=cfg['CD_inviscid'],baseline_Cp_min=cfg['Cp_min'],
            CD_outer_5_percent=float(forces[tip].sum(axis=0)@drag),
            max_condition=condition,truncated_stencils=stats['truncated_stencils'],boundary_cells=stats['boundary_quadratic_cells'],
            source=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest())
        if method=='native_topology':
            results[key]['native_gradient_sha256']=hashlib.sha256((replay/'native_gradient.csv').read_bytes()).hexdigest()
        print(key,results[key]['CL'],results[key]['CD'],results[key]['Cp_min'],flush=True)
    pairs=[]
    for old,new in [('coarse','medium'),('medium','fine')]+[(f'c{nc}_s36',f'c{nc}_s54') for nc in (36,54,72)]:
        delta=samples[new]-samples[old]
        metrics=dict(CL_relative_percent=100*abs(results[new]['CL']/results[old]['CL']-1),
            CD_relative_percent=100*abs(results[new]['CD']/results[old]['CD']-1),
            Cp_rms=float(np.sqrt(np.mean(delta**2))),Cp_p95=float(np.quantile(abs(delta),.95)))
        pairs.append(dict(old=old,new=new,**metrics,passed=all(v<=criteria[k] for k,v in metrics.items())))
    report=dict(method=method,condition_limit=args.condition_limit if method=='conditioned_ambient' else None,
        criteria=criteria,cases=results,pairs=pairs,
        simultaneous_passed=all(p['passed'] for p in pairs[:2]),
        all_held_out_pairs_passed=all(p['passed'] for p in pairs),production_solver_changed=False)
    write_report(report)
    print(json.dumps(pairs,indent=2))


def write_report(report):
    results=report['cases'];pairs=report['pairs']
    name={'ambient_affine':'tip_ambient_validation','boundary_quadratic':'tip_boundary_validation','native_topology':'tip_native_validation','conditioned_ambient':f"tip_conditioned_{(report.get('condition_limit') or 100):g}"}[report['method']]
    output=Path(__file__).parent/'results'/name
    output.mkdir(exist_ok=True)
    (output/'audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    with (output/'coefficients.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['case']+list(next(iter(results.values()))))
        writer.writeheader();writer.writerows(dict(case=k,**v) for k,v in results.items())
    with (output/'refinement.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(pairs[0]))
        writer.writeheader();writer.writerows(pairs)
    rows=''.join(f'<tr><td>{k}</td><td>{r["panels"]}</td><td>{r["CL"]:.7f}</td>'
                 f'<td>{r["CD"]:.7f}</td><td>{r["baseline_Cp_min"]:.3f}</td><td>{r["Cp_min"]:.3f}</td></tr>'
                 for k,r in results.items())
    checks=''.join(f'<tr><td>{p["old"]} → {p["new"]}</td>'+
                   ''.join(f'<td>{p[k]:.6g}</td>' for k in ('CL_relative_percent','CD_relative_percent','Cp_rms','Cp_p95'))+
                   f'<td>{p["passed"]}</td></tr>' for p in pairs)
    html=f'''<!doctype html><html lang="es"><meta charset="utf-8"><title>Validación de reconstrucción en puntas</title>
<style>body{{font:16px system-ui;max-width:1200px;margin:30px auto;padding:15px;color:#183047}}td,th{{padding:9px;border-bottom:1px solid #ccc}}table{{border-collapse:collapse}}</style>
<h1>Reconstrucción unilateral de presión en puntas</h1>
<p>Experimental reconstruction: {report['method']}. Nine saved solutions, unchanged
circulation and principal velocity. No pressure clipping or reference fitting.</p>
<p>boundary_quadratic uses three rings at open boundaries only; ambient_affine fits
an ambient 3D affine potential over two rings before projecting its derivative
onto each panel. conditioned_ambient additionally truncates singular directions
with relative singular value below 1 / condition_limit. It bounds the retained
condition number, at the cost of bias in discarded directions. All retain the wake cut. native_topology uses the installed FLOWPanel hybrid gradient
with topology-based TE cell selection; no potential or mesh changes.</p>
<p>Manufactured-field tests cover polynomial exactness, gauge and permutation
invariance. The ambient method also passes curved-surface and rotation checks.</p>
<p><strong>Validación aerodinámica completa: {report['all_held_out_pairs_passed']}.</strong>
Refinamiento simultáneo: {report['simultaneous_passed']}. Pasar una prueba de exactitud
polinómica no garantiza estabilidad sobre una solución aerodinámica discretizada.</p>
<p>No se incorporó esta variante al solver ni a la interfaz. Los picos de presión deben
examinarse junto con los coeficientes y todas las secuencias, sin elegir sólo la más favorable.</p>
<table><tr><th>Caso</th><th>Paneles</th><th>CL candidato</th><th>CD candidato</th><th>Cp mínimo original</th><th>Cp mínimo candidato</th></tr>{rows}</table>
<h2>Criterios sin modificar</h2><p>CL ≤1%; CD ≤5%; Cp RMS ≤0,02; Cp p95 ≤0,05.
Para el refinamiento simultáneo se exigen ambas parejas consecutivas.</p>
<table><tr><th>Pareja</th><th>ΔCL %</th><th>ΔCD %</th><th>Cp RMS</th><th>Cp p95</th><th>Cumple</th></tr>{checks}</table>
<p><a href="coefficients.csv">Coeficientes CSV</a> · <a href="refinement.csv">Refinamientos CSV</a> · <a href="audit.json">Auditoría y hashes</a></p></html>'''
    (output/'report.html').write_text(html,encoding='utf-8')


if __name__=='__main__':main()
