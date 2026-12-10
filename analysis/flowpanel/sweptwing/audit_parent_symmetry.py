"""Independent full-wing geometry, load and saved-view symmetry audit; headless."""
from pathlib import Path
import sys
import json
import tomllib
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk

folder=ROOT/'exports/flowpanel/weber/parent_panel_control/c122_s81'
audit=tomllib.loads((folder/'audit.toml').read_text())
source=Path(audit['source'])
cfg=tomllib.loads((source/'case.toml').read_text())
nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
tri=nodes[cells];centers=tri.mean(axis=1)
av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
areas=np.linalg.norm(av,axis=1);normals=av/areas[:,None]
half=len(cells)//2
reflection=np.array([1.,-1.,1.])
np.testing.assert_allclose(centers[half:],centers[:half]*reflection,atol=1e-10,rtol=0)
np.testing.assert_allclose(normals[half:],normals[:half]*reflection,atol=1e-8,rtol=0)
assert np.all(centers[:half,1]<0) and np.all(centers[half:,1]>0)
assert np.all(normals[:,2]*centers[:,2]>0)
assert len(np.unique(np.round(nodes,12),axis=0))==len(nodes), 'Duplicate coincident nodes'
edges=np.concatenate([cells[:,[i,(i+1)%3]] for i in range(3)])
unique,counts=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
assert counts.max()==2
graph=coo_matrix((np.ones(len(edges)),(edges[:,0],edges[:,1])),shape=(len(nodes),len(nodes)))
components,_=connected_components(graph,directed=False)
assert components==1
root_edges=np.all(abs(nodes[unique,1])<1e-12,axis=1)
assert root_edges.sum()==cfg['contour_intervals'] and np.all(counts[root_edges]==2)
boundary=unique[counts==1]
assert len(boundary)==2*cfg['contour_intervals']
np.testing.assert_allclose(abs(nodes[boundary,1]),cfg['bref_m']/2,atol=1e-12)
te=np.all(unique%cfg['contour_intervals']==0,axis=1)
assert te.sum()==2*cfg['span_intervals'] and np.all(counts[te]==2)
for name in ('gamma','cp','cp_raw'):
    values=np.loadtxt(folder/(name+'.csv'),delimiter=',');h=len(values)//2
    np.testing.assert_allclose(values[:h],values[h:],atol=1e-8,rtol=0)
velocity=np.loadtxt(folder/'velocity.csv',delimiter=',');h=len(velocity)//2
np.testing.assert_allclose(velocity[h:],velocity[:h]*reflection,atol=1e-8,rtol=0)
cp=np.repeat(np.loadtxt(folder/'cp.csv',delimiter=','),2)
q=.5*cfg['density_kg_m3']*cfg['speed_mps']**2
force=-q*cp[:,None]*av
left,right=force[:half].sum(axis=0),force[half:].sum(axis=0)
np.testing.assert_allclose(right,left*reflection,atol=1e-8,rtol=0)
area=cfg['sref_m2'];span=nodes[:,1].max()-nodes[:,1].min()
chord=np.ptp(nodes[:,0]-abs(nodes[:,1]))
np.testing.assert_allclose([span,chord,span*chord],[cfg['bref_m'],.49784,area],atol=1e-10)
alpha=np.deg2rad(cfg['aoa_deg']);drag=np.array([np.cos(alpha),0,np.sin(alpha)])
lift=np.cross(drag,[0,1,0])
coeff=np.array([(left+right)@lift,(left+right)@drag])/(q*area)
np.testing.assert_allclose(coeff,[audit['CL'],audit['CD']],atol=1e-11)
view_tri,view_cp,view_force=read_vtk(folder/'wingcad_view/results/wing_C.vtk')
np.testing.assert_array_equal(view_tri,tri)
np.testing.assert_array_equal(view_cp,cp)
np.testing.assert_allclose(view_force,force,atol=1e-12)
replay=tomllib.loads((ROOT/'exports/flowpanel/weber/parent_panel_validation/audit.toml').read_text())
result=dict(passed=True,connected_components=int(components),triangles=len(cells),
    triangles_per_half=half,parent_panels=len(cp)//2,independent_unknowns=audit['solved_unknowns'],
    root_shared_edges=int(root_edges.sum()),open_tip_edges=len(boundary),wake_edges=int(te.sum()),
    span_m=float(span),chord_m=float(chord),full_reference_area_m2=area,
    left_force_xyz_N=left.tolist(),right_force_xyz_N=right.tolist(),
    total_force_xyz_N=(left+right).tolist(),CL=float(coeff[0]),CD=float(coeff[1]),
    mirrored_Cp_max_difference=float(np.max(abs(cp[:half]-cp[half:]))),
    velocity_reflection_max_error=float(np.max(abs(velocity[h:]-velocity[:h]*reflection))),
    saved_direct_kernel_reflection_error_mps=audit['direct_reflection_velocity_error'],
    full_system_replay=replay,
    note='One complete connected wing, two semispans. Both halves contribute to influence and forces. No extra factor two. Span reflection only; upper/lower pressure is not forced equal at 4.2 degrees. Direct kernel reflection check in saved run samples 64 points, not every reflected target.')
dest=Path(__file__).parent/'results/parent_panel_control/symmetry_audit.json'
dest.write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
