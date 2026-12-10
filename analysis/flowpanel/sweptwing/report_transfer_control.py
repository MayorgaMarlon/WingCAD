"""Conditional attribution with explicitly measured transfer sensitivity."""
from pathlib import Path
import json,tomllib,hashlib
import numpy as np

def vrms(a):return float(np.sqrt(np.mean(np.sum(a*a,axis=-1))))

def main():
    root=Path(__file__).resolve().parents[3];base=root/'exports/flowpanel/weber'
    source=base/'shared_transfer_control';meta=json.loads((source/'transfer.json').read_text())
    for path,sha in meta['inputs'].items():assert hashlib.sha256((root/path).read_bytes()).hexdigest()==sha
    replay=tomllib.loads((source/'audit.toml').read_text());assert replay['baseline_replay_max_mps']<1e-7
    folders=[base/'shared_mode_span'/n for n in ('c36_s24','c36_s36')]
    mapping=[np.load(p/'sample_rows.npy') for p in folders]
    s=[np.loadtxt(p/'shared_total_velocity.csv',delimiter=',')[m] for p,m in zip(folders,mapping)]
    d=[np.loadtxt(p/'difference_total_velocity.csv',delimiter=',')[m] for p,m in zip(folders,mapping)]
    freestream=30*np.array([np.cos(np.deg2rad(4.2)),0,np.sin(np.deg2rad(4.2))])
    u=[a+b+freestream for a,b in zip(s,d)]
    changed=s[1]-s[0];rows=[];transferred={}
    for count in (8,16):
        t=np.loadtxt(source/f'velocity_{count}.csv',delimiter=',')[mapping[1]];transferred[count]=t
        potential=s[1]-t;operator=t-s[0]
        np.testing.assert_allclose(potential+operator,changed,atol=1e-12)
        cp={name:-np.sum((u[0]+u[1])*value,axis=-1)/900 for name,value in [('potential_on_fine',potential),('operator_plus_transfer',operator),('shared_total',changed)]}
        np.testing.assert_allclose(cp['potential_on_fine']+cp['operator_plus_transfer'],cp['shared_total'],atol=1e-12)
        rows.append(dict(neighbors=count,potential_on_fine_velocity_RMS=vrms(potential),operator_plus_transfer_velocity_RMS=vrms(operator),shared_total_velocity_RMS=vrms(changed),Cp_contribution_RMS={k:float(np.sqrt(np.mean(v*v))) for k,v in cp.items()}))
    sensitivity=vrms(transferred[8]-transferred[16])
    out=Path(__file__).parent/'results/shared_transfer_control';out.mkdir(parents=True,exist_ok=False)
    result=dict(cases=rows,transfer_velocity_sensitivity_RMS_mps=sensitivity,transfer_checks=meta,replay=replay,note='Operator term includes transfer and panel-sampling changes. This is conditional on interpolation; not a unique physical error decomposition. Boundary extrapolation is retained and counted.')
    (out/'audit.json').write_text(json.dumps(result,indent=2))
    table='<table><tr><th>Neighbors</th><th>Potential-on-fine RMS m/s</th><th>Operator + transfer RMS m/s</th><th>Total shared change RMS m/s</th></tr>'
    for r in rows:table+='<tr>'+''.join(f'<td>{r[k]:.7g}</td>' for k in ('neighbors','potential_on_fine_velocity_RMS','operator_plus_transfer_velocity_RMS','shared_total_velocity_RMS'))+'</tr>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1100px;margin:35px auto}td,th{padding:12px;border-bottom:1px solid #ccc}</style><h1>Shared-mode cross-mesh transfer control</h1><p>Medium potential transferred to the fine mesh. Same fine-mesh wake, gradient and induced-velocity operator. Two fixed affine interpolation settings, not fitted to benchmark values.</p>'+table+f'</table><p>Transfer-setting sensitivity: {sensitivity:.7g} m/s RMS. Affine reproduction passed. Roundtrip RMS in Gamma/(Vc): 0.005867 and 0.007043. 148 target centroids per half-wing lie outside the source centroid hull and require extrapolation.</p><p>'+result['note']+'</p><p>No flow was re-solved, no production change or convergence claim. Contributions are not independent error estimates and RMS values do not add.</p><a href="audit.json">Full audit</a>',encoding='utf-8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
