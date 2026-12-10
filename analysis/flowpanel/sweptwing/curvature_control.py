"""Manufactured-field control on original and flattened diagnostic wing meshes.

No aerodynamic solve. Flattening changes coordinates, normals and geometric
weights, but retains cells, vertex IDs and blocked trailing edges.
"""
from pathlib import Path
import sys
import json
import hashlib
import tomllib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient


def main():
    dest=Path(__file__).parent/'results/curvature_control'
    if dest.exists():raise FileExistsError('Previous experiment preserved')
    frozen=json.loads((Path(__file__).parent/'results/frozen_stage_control/frozen_inputs.json').read_text())
    def verify():
        for path,sha in frozen.items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==sha,path
    verify();dest.mkdir(parents=True)
    provenance=dict(inputs=frozen,experiment_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (dest/'provenance.json').write_text(json.dumps(provenance,indent=2))
    rows=[]
    for name in ('c36_s16','c36_s24','c36_s36'):
        folder=ROOT/'exports/flowpanel/weber'/('uniform_span_arc/medium' if name=='c36_s24' else 'uniform_span_cross/'+name)/'results'
        cfg=tomllib.loads((folder/'coefficients.toml').read_text())
        nodes,cells,_=load_fields(folder/'wing_C.vtk');centers=nodes[cells].mean(axis=1)
        c=cfg['sref_m2']/cfg['bref_m'];b=cfg['bref_m']
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-c)<1e-9))
        xc=(centers[:,0]-abs(centers[:,1]))/c;eta=abs(2*centers[:,1]/b)
        interior=(xc>.05)&(xc<.95)&(eta>.05)&(eta<.95)
        for shape in ('original','flat'):
            xyz=nodes.copy()
            if shape=='flat':xyz[:,2]=0
            points=xyz[cells].mean(axis=1)
            a=np.array([1.,-.3,.7])
            for field in ('affine','quadratic'):
                if field=='affine':values=1+points@a;derivative=np.broadcast_to(a,points.shape)
                else:values=np.sum(points**2,axis=1);derivative=2*points
                actual,n,_,_,condition=gradient(xyz,cells,values,te)
                exact=-.5*(derivative-n*np.sum(n*derivative,axis=1)[:,None])
                error=np.linalg.norm(actual-exact,axis=1)
                np.testing.assert_allclose(np.sum(actual*n,axis=1),0,atol=1e-12)
                if shape=='flat' and field=='affine':np.testing.assert_allclose(actual,exact,atol=1e-10)
                row=dict(case=name,shape=shape,field=field,panels=len(cells),
                         RMS_all=float(np.sqrt(np.mean(error**2))),
                         RMS_interior=float(np.sqrt(np.mean(error[interior]**2))),
                         max_interior=float(error[interior].max()),condition=float(condition))
                rows.append(row);print(json.dumps(row),flush=True)
    verify()
    note=('Flattened meshes are diagnostic only: upper and lower surfaces overlap. No aerodynamic flow is solved on them. '
          'Coordinates, normals, weights and normal-based neighbor eligibility change; this is not an isolated test of normals alone. '
          'Same connectivity, blocked TE edges, field formula and reconstruction algorithm. Quadratic fields need not be exact for a linear fit. '
          'Errors are unweighted per-cell; fixed chord resolution means span-only refinement need not eliminate curvature/truncation error.')
    (dest/'audit.json').write_text(json.dumps(dict(cases=rows,note=note),indent=2))
    table='<table><tr><th>Malla</th><th>Forma</th><th>Campo</th><th>RMS global</th><th>RMS interior</th></tr>'
    for r in rows:table+=f'<tr><td>{r["case"]}</td><td>{r["shape"]}</td><td>{r["field"]}</td><td>{r["RMS_all"]:.8g}</td><td>{r["RMS_interior"]:.8g}</td></tr>'
    (dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1100px;margin:35px auto}td,th{padding:10px;border-bottom:1px solid #ccc}</style><h1>Control de curvatura con campos conocidos</h1><p>Misma conectividad; coordenada z anulada únicamente en la copia diagnóstica. Sin resolver el flujo ni modificar producción.</p>'+table+'</table><p>'+note+'</p><a href="audit.json">Datos completos</a>',encoding='utf-8')


if __name__=='__main__':main()
