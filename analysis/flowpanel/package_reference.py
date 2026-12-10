"""Publish a completed native tutorial for the app, without Qt/VTK imports."""
from pathlib import Path
import sys,json,tomllib,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.wake_forces import from_solution
from analysis.flowpanel.sweptwing.compare import read_vtk

def package(raw,dest):
    raw=Path(raw);dest=Path(dest)
    cfg=tomllib.loads((raw/'coefficients.toml').read_text())
    halves=[load_fields(raw/f'wing_{s}.vtk') for s in ('L','R')]
    for nodes,cells,fields in halves:
        tri=nodes[cells]
        sign=np.sign(np.median(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])[:,2]*tri.mean(axis=1)[:,2]))
        assert sign in (-1,1)
        if sign<0:cells[:]=cells[:,[0,2,1]];fields['Gamma']*=-1
    nodes=np.vstack([h[0] for h in halves]);cells=np.vstack((halves[0][1],halves[1][1]+len(halves[0][0])))
    _,idx,inv=np.unique(np.round(nodes,11),axis=0,return_index=True,return_inverse=True)
    nodes=nodes[idx];cells=inv[cells]
    cp=np.concatenate([h[2]['Cp'] for h in halves]);force=np.vstack([h[2]['F'] for h in halves])
    gamma=np.concatenate([h[2]['Gamma'] for h in halves])
    assert len(cells)==cfg['panels']
    alpha=np.deg2rad(cfg['aoa_deg']);d=np.array([np.cos(alpha),0,np.sin(alpha)]);l=np.cross(d,[0,1,0])
    qS=.5*cfg['density_kg_m3']*cfg['speed_mps']**2*cfg['sref_m2']
    np.testing.assert_allclose([force.sum(axis=0)@l/qS,force.sum(axis=0)@d/qS],[cfg['CL'],cfg['CD_inviscid']],atol=1e-9,rtol=0)
    cfg.update(adapter='weber_ordered',units='m',result_only=True,reference_case=True,
               level='FLOWPanel original reference (2880 panels)',wake_segments=2*cfg['span_intervals'],
               Cp_min=float(cp.min()),Cp_max=float(cp.max()))
    cfg.update(from_solution(nodes,cells,{'Gamma':gamma},cfg))
    assert cfg['CL_wake']>0 and cfg['CD_trefftz']>0
    dest.mkdir(parents=True,exist_ok=False);results=dest/'results';results.mkdir()
    np.savetxt(dest/'nodes_C.csv',nodes,delimiter=',');np.savetxt(dest/'cells_C.csv',cells+1,delimiter=',',fmt='%d')
    vtk=results/'wing_C.vtk'
    with vtk.open('w') as f:
        f.write('# vtk DataFile Version 3.0\nFLOWPanel original reference\nASCII\nDATASET UNSTRUCTURED_GRID\n')
        f.write(f'POINTS {len(nodes)} double\n');np.savetxt(f,nodes,fmt='%.17g')
        f.write(f'CELLS {len(cells)} {4*len(cells)}\n');np.savetxt(f,np.column_stack((np.full(len(cells),3),cells)),fmt='%d')
        f.write(f'CELL_TYPES {len(cells)}\n');np.savetxt(f,np.full(len(cells),5),fmt='%d')
        f.write(f'CELL_DATA {len(cells)}\nSCALARS Cp double 1\nLOOKUP_TABLE default\n');np.savetxt(f,cp,fmt='%.17g')
        f.write('VECTORS F double\n');np.savetxt(f,force,fmt='%.17g')
    t,c,f=read_vtk(vtk);np.testing.assert_array_equal(c,cp);np.testing.assert_allclose(f,force,atol=0,rtol=0)
    text=''.join(f'{k} = {json.dumps(v)}\n' for k,v in cfg.items())
    (results/'coefficients.toml').write_text(text,encoding='utf-8')
    (dest/'provenance.json').write_text(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in raw.glob('*') if p.is_file()},indent=2))
    # Publish case metadata last; incomplete packages cannot be opened as cases.
    (dest/'case.toml').write_text(text,encoding='utf-8')
    print(dest,flush=True)
if __name__=='__main__':package(*sys.argv[1:3])
