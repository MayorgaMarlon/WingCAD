"""Insert CAD profile samples near LE while retaining all original sample nodes."""
from pathlib import Path
import sys
import json
import hashlib
import shutil
import tomllib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from app.application import AeroApplication
from analysis.flowpanel.sweptwing.prepare_ordered import cad_contour
from analysis.flowpanel.sweptwing.mesh_quality import stations,mirrored_cells,quality
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.gp import gp_Pnt


def main():
    base=ROOT/'exports/flowpanel/weber/uniform_span_arc'
    dest=ROOT/'exports/flowpanel/weber/leading_edge_insert_control';dest.mkdir()
    source=base/'source.wingcad';app=AeroApplication();app.abrir_proyecto(source)
    shape=app.documento.objetos[0].shape
    for name in ('source.wingcad','criteria.json'):shutil.copyfile(base/name,dest/name)
    for level in ('coarse','medium','fine'):
        old=base/level;folder=dest/level;folder.mkdir()
        cfg=tomllib.loads((old/'case.toml').read_text());nc=cfg['contour_intervals'];ns=cfg['span_intervals']
        original=stations(nc//2,'bounded')
        # Fixed geometric rule, independent of results: split all arc intervals
        # whose midpoints lie within the first 5% of the LE-to-TE side length.
        mid=(original[:-1]+original[1:])/2;extra=mid[mid<.05]
        fractions=np.sort(np.r_[original,extra]);count=len(fractions)-1
        contour=cad_contour(shape,count,'bounded','arc',fractions=fractions)/1000
        previous=np.loadtxt(old/'nodes_C.csv',delimiter=',').reshape(2*ns+1,nc,3)
        span=previous[:,0,1]
        nodes=np.array([[x+abs(y),y,z] for y in span for x,z in contour])
        # Every previous node survives; correspondence is established on root contour.
        root=previous[ns]
        distances=np.linalg.norm(root[:,None,:]-np.column_stack((contour[:,0],np.zeros(len(contour)),contour[:,1]))[None,:,:],axis=2)
        mapping=distances.argmin(axis=1)
        assert distances.min(axis=1).max()<1e-9
        np.testing.assert_allclose(nodes.reshape(2*ns+1,2*count,3)[:,mapping],previous,atol=1e-9,rtol=0)
        maxdist=0.
        for p in nodes[::max(1,len(nodes)//100)]:
            check=BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*(p*1000))).Vertex(),shape)
            assert check.IsDone() and check.Value()<.001
            maxdist=max(maxdist,check.Value())
        cells=mirrored_cells(nodes,2*count,ns)
        np.savetxt(folder/'nodes_C.csv',nodes,delimiter=',',fmt='%.17g')
        np.savetxt(folder/'cells_C.csv',cells+1,delimiter=',',fmt='%d')
        cfg.update(contour_intervals=2*count,panels=len(cells),spacing='bounded_plus_LE_midpoints',
            first_chord_interval_mm=float((contour[count-1,0]-contour[count,0])*1000),
            maximum_sampled_node_CAD_distance_mm=maxdist,inserted_LE_nodes_per_side=len(extra),
            experimental_reconstruction=False)
        (folder/'case.toml').write_text(''.join(f'{k} = {json.dumps(v)}\n' for k,v in cfg.items()))
        (folder/'control_audit.json').write_text(json.dumps(dict(original_node_file_sha256=hashlib.sha256((old/'nodes_C.csv').read_bytes()).hexdigest(),
            old_nodes_retained=True,maximum_root_node_difference_m=float(distances.min(axis=1).max()),
            inserted_arc_fractions=extra.tolist(),quality=quality(nodes,cells)),indent=2))
        print(level,len(cells),len(extra),flush=True)


if __name__=='__main__':main()
