"""Independent wake versus pressure diagnostics, using frozen solved strengths."""
from pathlib import Path
import sys,json,tomllib,hashlib
import numpy as np
from wake_forces import trefftz,from_solution

root=Path(__file__).resolve().parents[3]
out=Path(sys.argv[1]);out.mkdir(exist_ok=False)
validation=[]
for n in (64,128,256,512):
    y=np.linspace(-1,1,n+1);g=np.sqrt(1-((y[1:]+y[:-1])/2)**2)
    cl,cd=trefftz(np.column_stack((y,np.zeros(n+1))),g,1,1)
    validation.append(dict(segments=n,CL=cl,CD=cd,CL_exact=float(np.pi),CD_exact=float(np.pi/4),CD_relative_error=float(abs(cd/(np.pi/4)-1))))
assert all(b['CD_relative_error']<a['CD_relative_error'] for a,b in zip(validation,validation[1:]))
assert validation[-1]['CD_relative_error']<.002
rows=[];hashes={}
def load(source):
    cfg=tomllib.loads((source/'case.toml').read_text());cfg['wake_segments']=2*cfg['span_intervals']
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    return cfg,nodes,cells
def checked(folder):
    a=tomllib.loads((folder/'audit.toml').read_text());source=Path(a['source'])
    for f,h in a['source_hashes'].items():assert hashlib.sha256((source/f).read_bytes()).hexdigest()==h
    return source
def record(name,cfg,nodes,cells,gamma,force):
    alpha=np.deg2rad(cfg['aoa_deg']);d=np.array([np.cos(alpha),0,np.sin(alpha)]);l=np.array([-np.sin(alpha),0,np.cos(alpha)])
    qS=.5*cfg['density_kg_m3']*cfg['speed_mps']**2*cfg['sref_m2'];cf=force.sum(axis=0)/qS
    wake=from_solution(nodes,cells,{'Gamma':gamma},cfg)
    rows.append(dict(case=name,triangles=len(cells),CL_pressure=float(cf@l),CD_pressure=float(cf@d),
        axial_projection=float(cf[0]*d[0]),vertical_projection=float(cf[2]*d[2]),**wake))
    rows[-1]['pressure_minus_wake_CD']=rows[-1]['CD_pressure']-wake['CD_trefftz']
    np.testing.assert_allclose(rows[-1]['CD_pressure'],rows[-1]['axial_projection']+rows[-1]['vertical_projection'],atol=1e-14,rtol=0)
def pressure_force(cfg,nodes,cells,cp):
    t=nodes[cells];av=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])/2
    return -.5*cfg['density_kg_m3']*cfg['speed_mps']**2*cp[:,None]*av
base=root/'exports/flowpanel/weber/native_parent_stages_20261102_verified'
report=root/'exports/flowpanel/weber/native_parent_stage_report_20261104'
for level in ('coarse','medium'):
    f=base/level;cfg,nodes,cells=load(f/'native')
    info=tomllib.loads((f/'stages.toml').read_text());assert info['same_nodes_cells_normals_oriented_wake']
    for name,digest in info['source_hashes'].items():assert hashlib.sha256((f/'native'/name).read_bytes()).hexdigest()==digest
    record(level+'_native',cfg,nodes,cells,np.loadtxt(f/'native_gamma.csv',delimiter=','),np.loadtxt(f/'A_native/force.csv',delimiter=','))
    cp=np.repeat(np.loadtxt(report/level/'quadratic_candidate_cp.csv',delimiter=','),2)
    record(level+'_parent',cfg,nodes,cells,np.loadtxt(f/'parent_gamma_expanded.csv',delimiter=','),pressure_force(cfg,nodes,cells,cp))
    for path in (f/'native_gamma.csv',f/'parent_gamma_expanded.csv',f/'A_native/force.csv',report/level/'quadratic_candidate_cp.csv'):
        hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
for name in ('c122_s36','c122_s54','c122_s81','c183_s81'):
    folder=root/'exports/flowpanel/weber/parent_cross_20261101'/name
    source=checked(folder);cfg,nodes,cells=load(source)
    gamma=np.repeat(np.loadtxt(folder/'gamma.csv',delimiter=','),2)
    cpfile=root/'exports/flowpanel/weber/parent_cross_final_20261101'/name/'quadratic_candidate_cp.csv'
    cp=np.repeat(np.loadtxt(cpfile,delimiter=','),2)
    record(name,cfg,nodes,cells,gamma,pressure_force(cfg,nodes,cells,cp))
    for path in (folder/'gamma.csv',folder/'audit.toml',cpfile):hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
scope='Midpoint Trefftz diagnostic of the prescribed rigid wake; not a relaxed-wake solution or a substitute for pressure drag. Elliptic validation checks sign and normalization, not exact accuracy for the Weber wake. Native/parent pairs use identical connected meshes, not the published tutorial mesh. No empirical rescaling, clipping or smoothing.'
hashes[str(Path(__file__).with_name('wake_forces.py'))]=hashlib.sha256(Path(__file__).with_name('wake_forces.py').read_bytes()).hexdigest()
comparisons=[]
for level in ('coarse','medium'):
    a=next(r for r in rows if r['case']==level+'_native');b=next(r for r in rows if r['case']==level+'_parent')
    comparisons.append(dict(level=level,wake_CD_difference_percent=100*(b['CD_trefftz']/a['CD_trefftz']-1),pressure_CD_difference_percent=100*(b['CD_pressure']/a['CD_pressure']-1)))
result=dict(cases=rows,elliptic_validation=validation,same_mesh_comparisons=comparisons,scope=scope,inputs_sha256=hashes)
(out/'audit.json').write_text(json.dumps(result,indent=2))
table=''.join(f"<tr><td>{r['case']}</td><td>{r['triangles']}</td><td>{r['CL_pressure']:.6f}</td><td>{r['CL_wake']:.6f}</td><td>{r['CD_pressure']:.6f}</td><td>{r['CD_trefftz']:.6f}</td></tr>" for r in rows)
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}</style><h1>Ala Weber: presión frente a estela</h1><p>'+scope+'</p><table><tr><th>Caso</th><th>Triángulos</th><th>CL presión</th><th>CL estela</th><th>CD presión</th><th>CD estela</th></tr>'+table+'</table><p>La diferencia entre estimadores no identifica por sí sola cuál es correcto.</p><a href="https://mit-lae.github.io/TASOPT.jl/dev/aero/drag/">Referencia de cálculo de resistencia en el plano de Trefftz</a>',encoding='utf-8')
print(json.dumps(rows,indent=2))
