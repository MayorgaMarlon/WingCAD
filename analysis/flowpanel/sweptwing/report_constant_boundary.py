"""Report constant-strength cancellation at identical physical targets."""
from pathlib import Path
import json,tomllib
import numpy as np

def main():
    root=Path(__file__).resolve().parents[3]
    source=root/'exports/flowpanel/weber/constant_boundary_control_run2'
    data=tomllib.loads((source/'audit.toml').read_text())
    names=('c36_s16','c36_s24','c36_s36')
    arrays=[np.loadtxt(source/f'{n}_velocity.csv',delimiter=',') for n in names]
    data['successive_pairs']=[dict(old=a,new=b,RMS_velocity_difference_mps=float(np.sqrt(np.mean(np.sum((v-u)**2,axis=1))))) for a,b,u,v in zip(names,names[1:],arrays,arrays[1:])]
    prior=tomllib.loads((root/'exports/flowpanel/weber/prescribed_mode_control/c36_s24/audit.toml').read_text())
    assert prior['replay_max_mps']<1e-7
    saved=np.loadtxt(root/'exports/flowpanel/weber/prescribed_mode_control/c36_s24/constant_induced.csv',delimiter=',')
    data['medium_centroid_reproduction_max_mps']=float(abs(arrays[1]-saved).max())
    np.testing.assert_allclose(arrays[1],saved,atol=1e-7,rtol=0)
    dest=Path(__file__).parent/'results/constant_boundary_control';dest.mkdir(parents=True,exist_ok=False)
    (dest/'audit.json').write_text(json.dumps(data,indent=2))
    table='<table><tr><th>Mesh</th><th>Full vs boundary max m/s</th><th>Wake max m/s</th><th>Cancellation passed</th></tr>'
    for r in data['cases']:table+=f'<tr><td>{r["case"]}</td><td>{r["surface_boundary_max_difference_mps"]:.7g}</td><td>{r["wake_max_mps"]:.7g}</td><td>{r["cancellation_passed"]}</td></tr>'
    pairs='<ul>'+''.join(f'<li>{r["old"]} → {r["new"]}: {r["RMS_velocity_difference_mps"]:.7g} m/s RMS</li>' for r in data['successive_pairs'])+'</ul>'
    (dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1100px;margin:35px auto}td,th{padding:12px;border-bottom:1px solid #ccc}</style><h1>Constant potential: fixed-target cancellation control</h1><p>Identical 2322 physical targets from the medium mesh. Same constant strength Vc and zero gradient. All interior edge orientations checked.</p>'+table+'</table><h2>Fixed-target inter-mesh differences</h2>'+pairs+'<p>Compared with the earlier moving-centroid differences of 5.8720 and 2.1804 m/s. This is a constant-field operator control, not a solved wing or a proof of aerodynamic convergence. A successful constant test does not validate nonconstant strengths or near-surface derivative reconstruction.</p><a href="audit.json">Full audit</a>',encoding='utf-8')
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
