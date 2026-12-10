"""Prepare saved section cells for a frozen-strength velocity evaluation control."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare import section_samples,C


def main():
    source=ROOT/'exports/flowpanel/weber/chord_resolved/coarse/results/wing_C.vtk'
    nodes,cells,f=load_fields(source)
    output=ROOT/'exports/flowpanel/weber/velocity_kernel_control';output.mkdir()
    ids=np.unique(np.concatenate([s[:,2].astype(int) for eta in (.041,.163)
        for s in section_samples(nodes[cells],f['Cp'],eta)]))
    edges={}
    for i,cell in enumerate(cells):
        for ia in range(3):
            ib=(ia+1)%3;a,b=cell[[ia,ib]]
            if np.max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-C))<1e-9:
                edges.setdefault(tuple(sorted((a,b))),[]).append((i,ia,ib))
    shedding=[]
    for pair in edges.values():
        assert len(pair)==2
        upper,lower=sorted(pair,key=lambda p:-nodes[cells[p[0]],2].mean())
        shedding.append([upper[0],upper[2],upper[1],lower[0],lower[2],lower[1]])
    for name,array in [('nodes',nodes),('cells',cells+1),('gamma',f['Gamma']),('ids',ids+1),
                       ('shedding',np.array(shedding)+1),('expected',f['U'][ids]-f['Ugradmu'][ids]),
                       ('gradient',f['Ugradmu'][ids])]:
        np.savetxt(output/f'{name}.csv',array,delimiter=',',fmt='%.17g')
    (output/'input.json').write_text(json.dumps(dict(source=str(source.relative_to(ROOT)),
        sha256=hashlib.sha256(source.read_bytes()).hexdigest(),targets=len(ids)),indent=2))


if __name__=='__main__':main()
