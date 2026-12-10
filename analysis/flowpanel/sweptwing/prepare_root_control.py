"""Preserve wing panels and fields; optionally identify coincident root vertices."""
from pathlib import Path
import hashlib
import json
import shutil
import sys
import tomllib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields


def main():
    base=ROOT/'exports/flowpanel/weber';output=base/'root_connectivity_control';output.mkdir()
    provenance=[]
    for label,study,sub in [('cad','cad_official_method','results'),('official','official_refinement','')]:
        for level in ('coarse','medium','fine'):
            folder=base/study/level/sub;dest=output/f'{label}_{level}';dest.mkdir()
            shutil.copyfile(folder/'coefficients.toml',dest/'case.toml')
            cfg=tomllib.loads((dest/'case.toml').read_text())
            blocks=[];groups=[];node_offset=0;cell_offset=0
            for side,sign in [('L',1),('R',-1)]:
                source=folder/f'wing_{side}.vtk';nodes,cells,fields=load_fields(source)
                provenance.append(dict(path=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
                edges={}
                for i,cell in enumerate(cells):
                    for a,b in zip(cell,np.roll(cell,-1)):
                        if np.max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-.49784))<1e-9:
                            edges.setdefault(tuple(sorted((a,b))),[]).append(i)
                for pair in edges.values():
                    assert len(pair)==2
                    upper,lower=sorted(pair,key=lambda i:-nodes[cells[i],2].mean())
                    groups.append(np.array([upper,upper+1,lower,lower-1])+cell_offset)
                oriented=cells if sign==1 else cells[:,[0,2,1]]
                blocks.append((nodes,oriented+node_offset,sign*fields['Gamma'],fields))
                node_offset+=len(nodes);cell_offset+=len(cells)
            nodes=np.concatenate([b[0] for b in blocks]);cells=np.concatenate([b[1] for b in blocks])
            mapping=np.arange(len(nodes));lookup={};merged=0;max_shift=0.
            for i,p in enumerate(nodes):
                if abs(p[1])<1e-12:
                    key=tuple(np.round(p[[0,2]],12))
                    if key in lookup:
                        mapping[i]=lookup[key];merged+=1;max_shift=max(max_shift,float(np.linalg.norm(p-nodes[mapping[i]])))
                    else:lookup[key]=i
            assert merged==cfg['contour_intervals'] and max_shift<1e-10
            used=np.unique(mapping);compact=np.full(len(nodes),-1);compact[used]=np.arange(len(used))
            welded_cells=compact[mapping[cells]];welded_nodes=nodes[used]
            np.testing.assert_allclose(welded_nodes[welded_cells],nodes[cells],atol=1e-10,rtol=0)
            for variant,xyz,tri in [('disconnected',nodes,cells),('welded',welded_nodes,welded_cells)]:
                np.savetxt(dest/f'nodes_{variant}.csv',xyz,delimiter=',',fmt='%.17g')
                np.savetxt(dest/f'cells_{variant}.csv',tri+1,delimiter=',',fmt='%d')
            np.savetxt(dest/'groups.csv',np.array(groups)+1,delimiter=',',fmt='%d')
            np.savetxt(dest/'gamma.csv',np.concatenate([b[2] for b in blocks]),delimiter=',',fmt='%.17g')
            for name,field in [('gradient','Ugradmu'),('Cp','Cp'),('F','F')]:
                np.savetxt(dest/f'{name}.csv',np.concatenate([b[3][field] for b in blocks]),delimiter=',',fmt='%.17g')
            np.savetxt(dest/'principal.csv',np.concatenate([b[3]['U']-b[3]['Ugradmu'] for b in blocks]),delimiter=',',fmt='%.17g')
            (dest/'mesh_audit.json').write_text(json.dumps(dict(merged_root_vertices=merged,maximum_coordinate_change_m=max_shift)))
    (output/'inputs.json').write_text(json.dumps(provenance,indent=2))


if __name__=='__main__':main()
