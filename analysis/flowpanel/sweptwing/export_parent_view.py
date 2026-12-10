"""Package saved parent-panel results for WingCAD without loading Qt or VTK."""
from pathlib import Path
import sys
import json
import shutil
import tomllib
import argparse
import hashlib
import numpy as np

root=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(root))
from analysis.flowpanel.sweptwing.compare import read_vtk, L, D, Q

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('name',nargs='?',default='c122_s81')
parser.add_argument('--solved-base',type=Path,default=root/'exports/flowpanel/weber/parent_panel_control')
parser.add_argument('--reconstruction-base',type=Path)
parser.add_argument('--runnable', action='store_true', help='Publish a new app run with its grouped solver available.')
args=parser.parse_args();name=args.name
saved=args.solved_base/name
audit=tomllib.loads((saved/'audit.toml').read_text())
assert audit['complete']
source=Path(audit['source'])
for filename,digest in audit['source_hashes'].items():
    assert hashlib.sha256((source/filename).read_bytes()).hexdigest()==digest
config=tomllib.loads((source/'case.toml').read_text())
record=audit;pressure=saved/'cp.csv'
method='parent panels / center collocation / LS gradient'
if args.reconstruction_base:
    candidate=args.reconstruction_base/name
    metadata=json.loads((candidate/'audit.json').read_text())
    record=next(r for r in metadata['records'] if r['method']=='quadratic_candidate')
    pressure=candidate/'quadratic_candidate_cp.csv'
    velocity=np.loadtxt(candidate/'quadratic_candidate_velocity.csv',delimiter=',')
    np.testing.assert_allclose(1-np.sum(velocity**2,axis=1)/config['speed_mps']**2,
                              np.loadtxt(candidate/'quadratic_candidate_cp_raw.csv',delimiter=','),atol=1e-12,rtol=0)
    np.testing.assert_allclose(np.loadtxt(candidate/'principal.csv',delimiter=','),
                              np.loadtxt(saved/'principal_direct.csv',delimiter=','),atol=1e-8,rtol=0)
    method='parent panels / center collocation / quadratic gradient (experimental)'
dest=saved/'wingcad_view'
dest.mkdir(exist_ok=False)
results=dest/'results';results.mkdir()
for filename in ('nodes_C.csv','cells_C.csv'):
    shutil.copyfile(source/filename,dest/filename)
config.update(level=config.get('level',name) if args.runnable else name+' - parent panels (saved result)',result_only=not args.runnable,
              pressure_reconstruction=method,panels=audit['triangles'])
(dest/'case.toml').write_text(''.join(f'{k} = {json.dumps(v)}\n' for k,v in config.items()),encoding='utf-8')
coeff=dict(config,CL=record['CL'],CD_inviscid=record['CD'],Cp_min=record['Cp_min'],
           Cp_max=record['Cp_max'],normal_velocity_residual_mps=audit['normal_residual'],
           parent_panels=audit['unknowns'],solved_unknowns=audit['solved_unknowns'])
(results/'coefficients.toml').write_text(''.join(f'{k} = {json.dumps(v)}\n' for k,v in coeff.items()),encoding='utf-8')
nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
cp=np.repeat(np.loadtxt(pressure,delimiter=','),2)
assert len(cp)==len(cells)
# Derive force directions and dynamic pressure from this saved case.
angle=np.deg2rad(config['aoa_deg']);D=np.array([np.cos(angle),0.,np.sin(angle)])
L=np.cross(D,[0.,1.,0.]);Q=.5*config['density_kg_m3']*config['speed_mps']**2
tri=nodes[cells]
area_vectors=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
forces=-Q*cp[:,None]*area_vectors
path=results/'wing_C.vtk'
with path.open('w',encoding='ascii') as stream:
    stream.write('# vtk DataFile Version 3.0\nWingCAD saved parent-panel pressure\nASCII\nDATASET UNSTRUCTURED_GRID\n')
    stream.write(f'POINTS {len(nodes)} double\n');np.savetxt(stream,nodes,fmt='%.17g')
    stream.write(f'CELLS {len(cells)} {4*len(cells)}\n')
    np.savetxt(stream,np.column_stack((np.full(len(cells),3),cells)),fmt='%d')
    stream.write(f'CELL_TYPES {len(cells)}\n');np.savetxt(stream,np.full(len(cells),5),fmt='%d')
    stream.write(f'CELL_DATA {len(cells)}\nSCALARS Cp double 1\nLOOKUP_TABLE default\n');np.savetxt(stream,cp,fmt='%.17g')
    stream.write('VECTORS F double\n');np.savetxt(stream,forces,fmt='%.17g')
read_tri,read_cp,read_force=read_vtk(path)
np.testing.assert_array_equal(read_cp,cp)
np.testing.assert_allclose(read_tri,tri,atol=0,rtol=0)
np.testing.assert_allclose([read_force.sum(axis=0)@L/(Q*config['sref_m2']),
                            read_force.sum(axis=0)@D/(Q*config['sref_m2'])],
                           [record['CL'],record['CD']],atol=1e-11)
(dest/'provenance.json').write_text(json.dumps(dict(solved=str(saved.resolve()),pressure=str(pressure.resolve()),
    pressure_sha256=hashlib.sha256(pressure.read_bytes()).hexdigest(),method=method,result_only=not args.runnable),indent=2))
print(dest)
