"""Attribute adjacent Cp differences, without treating contributions as errors."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import section_samples
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields


def main():
    base=ROOT/'exports/flowpanel/weber/velocity_kernel_control'
    provenance=json.loads((base/'input.json').read_text())
    source=ROOT/provenance['source']
    assert hashlib.sha256(source.read_bytes()).hexdigest()==provenance['sha256']
    nodes,cells,f=load_fields(source)
    ids=np.loadtxt(base/'ids.csv',delimiter=',',dtype=int)-1
    indices={int(cell):i for i,cell in enumerate(ids)}
    parts={k:np.loadtxt(base/'wake_decomposition'/f'{k}.csv',delimiter=',') for k in ('surface','wake')}
    parts['gradient']=f['Ugradmu'][ids]
    direction=np.array([np.cos(np.deg2rad(4.2)),0.,np.sin(np.deg2rad(4.2))])
    np.testing.assert_allclose(parts['surface']+parts['wake']+parts['gradient']+30*direction,f['U'][ids],atol=1e-7,rtol=0)
    rows=[]
    for eta in (.041,.163):
        for side,section in enumerate(section_samples(nodes[cells],f['Cp'],eta)):
            for k in range(1,len(section)):
                a,b=section[k-1:k+1,2].astype(int);ia,ib=indices[a],indices[b]
                u=f['U'][a]+f['U'][b]
                terms={name:float(-u@(v[ib]-v[ia])/900) for name,v in parts.items()}
                raw=1-np.sum(f['U'][[a,b]]**2,axis=1)/900
                terms['Kutta']=float((f['Cp'][b]-raw[1])-(f['Cp'][a]-raw[0]))
                delta=float(f['Cp'][b]-f['Cp'][a])
                np.testing.assert_allclose(sum(terms.values()),delta,atol=1e-7,rtol=0)
                rows.append(dict(eta=eta,side=('upper','lower')[side],from_cell=int(a),to_cell=int(b),
                    x_c=float(section[k,0]),last=k==len(section)-1,delta_Cp=delta,**terms))
    out=Path(__file__).parent/'results/wake_jumps';out.mkdir(parents=True,exist_ok=True)
    final=[r for r in rows if r['last']]
    (out/'audit.json').write_text(json.dumps(dict(inputs=provenance,final_jumps=final,all_jumps=rows),indent=2))
    table='<table><tr><th>eta</th><th>Jump</th><th>Surface velocity</th><th>Wake velocity</th><th>Gradient</th><th>Kutta</th></tr>'
    for r in final:
        table+='<tr>'+''.join(f'<td>{r[k]:.8g}</td>' for k in ('eta','delta_Cp','surface','wake','gradient','Kutta'))+'</tr>'
    table+='</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Wake pressure jump audit</title>'
        '<style>body{font:17px system-ui;margin:35px}td,th{padding:12px;border-bottom:1px solid #ccc}</style>'
        '<h1>Trailing-edge jump decomposition</h1><p>Upper then lower surface at each eta. Original saved solution; no smoothing or clipping.</p>'+table+
        '<p>Exact adjacent-cell Bernoulli decomposition. Contributions are not independent error estimates. Full data and cell IDs: <a href="audit.json">audit.json</a>.</p>',encoding='utf-8')
    print(json.dumps(final,indent=2))


if __name__=='__main__':main()
