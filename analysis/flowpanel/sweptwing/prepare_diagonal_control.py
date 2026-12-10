"""Flip each planar quad diagonal, preserving nodes, surface and mirror symmetry."""
from pathlib import Path
import sys
import json
import shutil
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.mesh_quality import quality


def flip_diagonals(nodes,cells):
    result=[]
    for a,b in cells.reshape(-1,2,3):
        shared=set(a)&set(b)
        assert len(shared)==2 and len(set(a)|set(b))==4
        u=next(iter(set(a)-shared));v=next(iter(set(b)-shared));s,t=sorted(shared)
        old=nodes[np.array([a,b])]
        oldvec=np.cross(old[:,1]-old[:,0],old[:,2]-old[:,0]);normal=oldvec[0]/np.linalg.norm(oldvec[0])
        assert abs((nodes[v]-nodes[a[0]])@normal)<1e-10, 'Nonplanar quad changes geometry'
        new=np.array([[u,s,v],[u,v,t]])
        for row in new:
            p=nodes[row]
            if np.cross(p[1]-p[0],p[2]-p[0])@normal<0:row[:]=row[[0,2,1]]
        p=nodes[new];vec=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0])
        np.testing.assert_allclose(vec.sum(axis=0),oldvec.sum(axis=0),atol=1e-12,rtol=1e-9)
        np.testing.assert_allclose(np.linalg.norm(vec,axis=1).sum(),np.linalg.norm(oldvec,axis=1).sum(),atol=1e-12,rtol=1e-9)
        result.extend(new)
    return np.array(result)


def main():
    source=ROOT/'exports/flowpanel/weber/uniform_span_arc'
    output=ROOT/'exports/flowpanel/weber/diagonal_control';output.mkdir()
    shutil.copyfile(source/'criteria.json',output/'criteria.json')
    for level in ('coarse','medium','fine'):
        src=source/level;dest=output/level;dest.mkdir()
        for name in ('nodes_C.csv','case.toml'):shutil.copyfile(src/name,dest/name)
        nodes=np.loadtxt(src/'nodes_C.csv',delimiter=',');cells=np.loadtxt(src/'cells_C.csv',delimiter=',',dtype=int)-1
        new=flip_diagonals(nodes,cells)
        q=quality(nodes,new);assert q['unmatched_reflected_triangles']==0
        np.savetxt(dest/'cells_C.csv',new+1,delimiter=',',fmt='%d')
        cfg=(dest/'case.toml').read_text().replace('triangulation = "mirrored_shortest"','triangulation = "mirrored_flipped"')
        (dest/'case.toml').write_text(cfg)
        (dest/'control_audit.json').write_text(json.dumps(dict(quality=q,
            source_nodes_sha256=hashlib.sha256((src/'nodes_C.csv').read_bytes()).hexdigest(),
            source_cells_sha256=hashlib.sha256((src/'cells_C.csv').read_bytes()).hexdigest(),
            nodes_identical=(src/'nodes_C.csv').read_bytes()==(dest/'nodes_C.csv').read_bytes(),
            planar_surface_preserved=True),indent=2))
        print(level,len(cells),flush=True)


if __name__=='__main__':main()
