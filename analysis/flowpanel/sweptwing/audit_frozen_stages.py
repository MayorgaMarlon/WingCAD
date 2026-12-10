"""Frozen-input controls: saved solver replay, manufactured gradients and sampling.

Does not solve or change a mesh. Analytic ambient affine fields are restricted
to each planar triangle; exact surface derivative is its tangent projection.
"""
from pathlib import Path
import hashlib
import json
import sys
import tomllib
import numpy as np
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields, gradient
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    base = ROOT/'exports/flowpanel/weber'
    out = Path(__file__).parent/'results/frozen_stage_control'
    out.mkdir(parents=True, exist_ok=True)
    if (out/'audit.json').exists():
        raise RuntimeError('Existing completed results preserved')
    folders = {name:base/'uniform_span_cross'/name/'results' for name in
               ('c24_s24','c54_s24','c36_s16','c36_s36')}
    folders['c36_s24'] = base/'uniform_span_arc/medium/results'
    paths = [p/f for p in folders.values() for f in ('wing_C.vtk','coefficients.toml')]
    paths += [Path(__file__), Path(__file__).with_name('reconstruct_pressure.py'),
              Path(__file__).parent.parent/'topology_gradient.jl',
              Path(__file__).with_name('solve_ordered.jl'),
              Path(__file__).with_name('compare_ordered.py')]
    sphere = Path(__file__).parent/'results/sphere_coupled_validation/audit.toml'
    paths.append(sphere)
    frozen = {str(p.relative_to(ROOT)):digest(p) for p in paths}
    (out/'frozen_inputs.json').write_text(json.dumps(frozen,indent=2))
    rows=[]
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    for name,folder in folders.items():
        cfg=tomllib.loads((folder/'coefficients.toml').read_text())
        assert cfg['pressure_reconstruction']=='least_squares' and cfg['connected_root']
        assert cfg['speed_mps']==30 and cfg['aoa_deg']==4.2
        nodes,cells,f=load_fields(folder/'wing_C.vtk')
        tri=nodes[cells];center=tri.mean(axis=1)
        chord=cfg['sref_m2']/cfg['bref_m'];span=cfg['bref_m']
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-chord)<1e-9))
        replay,normals,areas,wake,_=gradient(nodes,cells,f['Gamma'],te)
        np.testing.assert_allclose(replay,f['Ugradmu'],atol=1e-8,rtol=1e-8)
        principal=f['U']-f['Ugradmu']
        cp=1-np.sum((principal+replay)**2,axis=1)/cfg['speed_mps']**2
        for i,j in wake:cp[i]=cp[j]=(cp[i]+cp[j])/2
        np.testing.assert_allclose(cp,f['Cp'],atol=1e-8,rtol=1e-8)
        masks={'all':np.ones(len(cells),bool), 'interior':
               (abs(2*center[:,1]/span)>.05)&(abs(2*center[:,1]/span)<.95)&
               ((center[:,0]-abs(center[:,1]))/chord>.05)&
               ((center[:,0]-abs(center[:,1]))/chord<.95)}
        errors={}
        for label,vector in [('constant',np.zeros(3)),('x',np.eye(3)[0]),
                             ('y',np.eye(3)[1]),('z',np.eye(3)[2])]:
            actual=gradient(nodes,cells,1+center@vector,te)[0]
            exact=-.5*(vector-normals*(normals@vector)[:,None])
            error=np.linalg.norm(actual-exact,axis=1)
            if label=='constant':np.testing.assert_allclose(actual,0,atol=1e-12)
            errors[label]={region:dict(RMS=float(np.sqrt(np.mean(error[m]**2))),
                         maximum=float(error[m].max())) for region,m in masks.items()}
        sampling={}
        for label,values,exact in [('constant',np.ones(len(cells)),np.ones_like(x)),
                                  ('x',(center[:,0]-abs(center[:,1]))/chord,x),
                                  ('eta',2*center[:,1]/span,eta)]:
            sampled=[]
            for upper in (True,False):
                mask=(center[:,1]>0)&((center[:,2]>=0)==upper)
                sampled.append(sample_panels(tri[mask],values[mask],x,eta))
            error=np.array(sampled)-exact
            assert np.isfinite(error).all()
            if label=='constant':np.testing.assert_allclose(error,0,atol=1e-12)
            sampling[label]=float(np.sqrt(np.mean(error**2)))
        rows.append(dict(case=name,panels=len(cells),gradient_errors=errors,
                    sampling_RMS=sampling,gradient_replay_max=float(abs(replay-f['Ugradmu']).max()),
                    Cp_replay_max=float(abs(cp-f['Cp']).max())))
        print(name,json.dumps(rows[-1]),flush=True)
    for relative,sha in frozen.items():assert digest(ROOT/relative)==sha,relative
    known=tomllib.loads(sphere.read_text());assert known['complete']
    ls=sorted([r for r in known['cases'] if r['method']=='least_squares'],key=lambda r:r['panels'])
    sphere_pass=all(a['Cp_RMS_error']>b['Cp_RMS_error'] for a,b in zip(ls,ls[1:])) and ls[-1]['Cp_RMS_error']<known['Cp_RMS_limit']
    result=dict(cases=rows,frozen_inputs=frozen,sphere_existing_validation=ls,
                sphere_Cp_check_passed=sphere_pass,
                limits='Affine restriction checks test consistency, not an exact aerodynamic wing solution. Sphere evidence is reused, not newly solved. Sampling errors are not subtractable from actual Cp RMS.')
    (out/'audit.json').write_text(json.dumps(result,indent=2))
    table='<table><tr><th>Case</th><th>Interior affine x RMS</th><th>Interior affine y RMS</th><th>Interior affine z RMS</th><th>Sampling x RMS</th><th>Sampling eta RMS</th></tr>'
    for r in rows:
        values=[r['gradient_errors'][k]['interior']['RMS'] for k in ('x','y','z')]+[r['sampling_RMS'][k] for k in ('x','eta')]
        table+='<tr><td>'+r['case']+'</td>'+''.join(f'<td>{v:.7g}</td>' for v in values)+'</tr>'
    table+='</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Frozen stage controls</title><style>body{font:17px system-ui;max-width:1200px;margin:35px auto}td,th{padding:12px;border-bottom:1px solid #ccc}</style><h1>Frozen configuration: stage controls</h1><p>Independent affine fields on the actual wing meshes; no aerodynamic coefficients fitted, no mesh or solver changes.</p>'+table+f'<p>Existing coupled sphere Cp validation passed: {sphere_pass}; finest Cp RMS {ls[-1]["Cp_RMS_error"]:.7g}. This does not validate open wing boundaries.</p><p>Saved Julia gradients and Cp are independently replayed in Python. Analytic affine surface gradients are tangent projections; nonzero errors measure reconstruction consistency on these curved faceted meshes. Constant fields are checked exactly. All frozen hashes checked again after evaluation.</p><p>'+result['limits']+'</p><a href="audit.json">Full numerical audit</a>',encoding='utf-8')


if __name__=='__main__':main()
