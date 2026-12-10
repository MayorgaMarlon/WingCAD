"""Reproducible potential perturbation test; no new aerodynamic solution."""
from pathlib import Path
import json
import sys
import tomllib
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient


def main():
    folder=ROOT/'exports/flowpanel/weber/chord_resolved/coarse'
    source=folder/'results/wing_C.vtk'
    cfg=tomllib.loads((folder/'results/coefficients.toml').read_text())
    nodes,cells,fields=load_fields(source)
    speed=cfg['speed_mps'];chord=cfg['sref_m2']/cfg['bref_m']
    te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-chord)<1e-9))
    # Same dimensionless perturbation and seed for every reconstruction.
    noise=np.random.default_rng(20261012).normal(size=len(cells))
    noise/=np.sqrt(np.mean(noise**2))
    amplitude=1e-6*speed*chord
    methods={'baseline':{},'ambient':{'ambient_affine':True}}
    methods.update({f'conditioned_{limit}':dict(conditioned_ambient=True,condition_limit=limit) for limit in (10,100,1000)})
    rows=[]
    for name,options in methods.items():
        first=gradient(nodes,cells,fields['Gamma'],te,**options)
        perturbed=gradient(nodes,cells,fields['Gamma']+amplitude*noise,te,**options)
        response=np.linalg.norm(perturbed[0]-first[0],axis=1)/speed
        # With geometry-fixed SVD filtering, the map remains linear in Gamma.
        perturbation_only=gradient(nodes,cells,amplitude*noise,te,**options)[0]
        np.testing.assert_allclose(perturbed[0]-first[0],perturbation_only,atol=2e-8,rtol=1e-6)
        rows.append(dict(method=name,max_retained_condition=first[-1],
            rms_delta_velocity_over_speed=float(np.sqrt(np.mean(response**2))),
            max_delta_velocity_over_speed=float(response.max())))
        print(rows[-1],flush=True)
    result=dict(case=str(folder.relative_to(ROOT)),input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        seed=20261012,potential_noise_rms_over_speed_chord=1e-6,
        note='Numerical perturbation of saved potential; not mesh convergence or a physical uncertainty estimate.',results=rows)
    output=Path(__file__).parent/'results/gradient_sensitivity'
    output.mkdir(exist_ok=True)
    (output/'perturbation.json').write_text(json.dumps(result,indent=2),encoding='utf-8')


if __name__=='__main__':main()
