"""Frozen headless review; all output goes to a fresh study directory."""
from pathlib import Path
import sys, json, hashlib, tomllib, ctypes, subprocess, datetime, csv
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis/flowpanel/sweptwing'))
from reconstruct_pressure import load_fields
from wake_forces import wake_trace, trefftz
BASE = ROOT/'exports/flowpanel/weber'
OUT = BASE/('chord_review_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S'))
OUT.mkdir()
print(OUT, flush=True)
def dump(path, obj): path.write_text(json.dumps(obj, indent=2), encoding='utf-8')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def memory():
    class Status(ctypes.Structure):
        _fields_=[('length',ctypes.c_ulong),('load',ctypes.c_ulong)]+[(s,ctypes.c_ulonglong) for s in ('total','available','total_page','available_page','total_virtual','available_virtual','extended')]
    s=Status();s.length=ctypes.sizeof(s)
    assert ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
    return {k:getattr(s,k) for k in ('total','available','total_page','available_page')}
native=Path.home()/'.julia/packages/FLOWPanel/mJsRb/examples/sweptwing.jl'
runner=ROOT/'analysis/flowpanel/sweptwing/run_reference_refinement.jl'
hashes={str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p):sha(p) for p in [Path(__file__),runner,ROOT/'analysis/flowpanel/sweptwing/solve_ordered.jl',ROOT/'analysis/flowpanel/sweptwing/wake_forces.py',native]}
protocol=dict(date=datetime.datetime.now().astimezone().isoformat(),hashes=hashes,
 criteria='Successive changes use previous value as denominator. Stable trend requires last TWO pairs below 1% for BOTH wake CL and Trefftz CD. No continuum-limit claim from four points; no tuning to CAD. Pressure reported separately.',
 method='Native FLOWPanel 2.0 tutorial; n_span=36 fixed; only chord resolution changed; in-place LU of same equations; no previews or GUI.',
 memory_rule='Sequential solves only; require 1.5 * 8*N*N + 2 GiB free physical RAM and commit before launch; otherwise skip and record.',memory_initial=memory())
dump(OUT/'protocol.json',protocol)
csvdir=ROOT/'reports/gamma_review_20261210'
gammas=[np.genfromtxt(csvdir/f'Gamma_{n}.csv',delimiter=',',names=True) for n in ('WingCAD_c122_s81_cosine','FLOWPanel_18x60')]
b=2.4892;S=b*b/5;U=30;alpha=np.deg2rad(4.2)
independent=[]
for name,a in zip(('WingCAD','tutorial18x60'),gammas):
    edges=np.r_[a['y_start_m'],a['y_end_m'][-1]];g=a['Gamma_m2_per_s'];mid=(edges[:-1]+edges[1:])/2
    jumps=np.r_[-g[0],g[:-1]-g[1:],g[-1]]
    # Independent planar strip formula, no project Trefftz function.
    down=np.array([sum(jumps/(2*np.pi*(v-edges))) for v in mid])
    cl=2*np.sum(g*np.diff(edges))/(U*S)
    cd=-np.sum(g*down*np.diff(edges))/(U*U*S)
    trace=np.c_[edges,-np.sin(alpha)*(abs(edges)+.49784)]
    actual=trefftz(trace,g,U,S)
    independent.append(dict(case=name,CL=cl,CD_flat_independent=cd,CL_project=actual[0],CD_project_projected_wake=actual[1],width_min_mm=float(np.diff(edges).min()*1000),width_max_mm=float(np.diff(edges).max()*1000)))
ratios=[]
for count in (40,80,160):
    # Bands on full span; symmetrize mirror bands after exact overlap averaging.
    edges=np.linspace(-b/2,b/2,count+1);mid=(edges[:-1]+edges[1:])/b
    avg=[]
    for a in gammas:
        overlap=np.maximum(0,np.minimum(edges[1:,None],a['y_end_m'])-np.maximum(edges[:-1,None],a['y_start_m']))
        assert np.allclose(overlap.sum(axis=1),np.diff(edges))
        v=overlap@a['Gamma_m2_per_s']/np.diff(edges);avg.append((v+v[::-1])/2)
    w,t=avg;k=float(w@t/(t@t));res=float(np.linalg.norm(w-k*t)/np.linalg.norm(w))
    samples=[dict(eta=float(mid[i]),ratio=float(w[i]/t[i])) for target in (.01,.24,.54,.76,.91,.99) for i in [int(np.argmin(abs(mid-target)))]]
    ratios.append(dict(full_span_bands=count,k=k,relative_RMS_percent=res*100,samples=samples))
    np.savetxt(OUT/f'gamma_common_{count}.csv',np.c_[mid,w,t,w/t],delimiter=',',header='eta,Gamma_CAD,Gamma_tutorial,ratio',comments='')
saved=json.loads((BASE/'trefftz_primary_verified_20261110/audit.json').read_text())['cases']
uniform=[r for r in saved if r['case'] in ('parent_cross_20261101/c122_s81','parent_cross_20261101/c183_s81')]
dump(OUT/'part1.json',dict(independent=independent,ratios=ratios,uniform=uniform))
def native_metrics(folder):
    cfg=tomllib.loads((folder/'coefficients.toml').read_text());cfg.update(bref_m=b,sref_m2=S,wake_segments=2*cfg['span_intervals'])
    assert cfg.get('official_source_sha256',cfg.get('source_sha256'))==sha(native)
    halves=[]
    for side in ('L','R'):
        n,c,f=load_fields(folder/f'wing_{side}.vtk');tri=n[c]
        orient=int(np.sign(np.median(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])[:,2]*tri.mean(axis=1)[:,2])))
        assert orient== (1 if side=='L' else -1)
        if orient<0:c=c[:,[0,2,1]];f['Gamma']=-f['Gamma']
        halves.append((n,c,f))
    n=np.vstack([h[0] for h in halves]);c=np.vstack((halves[0][1],halves[1][1]+len(halves[0][0])))
    _,idx,inv=np.unique(np.round(n,11),axis=0,return_index=True,return_inverse=True)
    g=np.concatenate([h[2]['Gamma'] for h in halves]);boundary,trace,g= wake_trace(n[idx],inv[c],{'Gamma':g},cfg)
    cl,cd=trefftz(trace,g,U,S)
    return dict(folder=str(folder),n_rfl=cfg['contour_intervals']//6,n_span=cfg['span_intervals'],triangles=len(c),CL_wake=cl,CD_trefftz=cd,e_wake=cl*cl/(np.pi*5*cd),CL_pressure=cfg['CL'],CD_pressure=cfg['CD_inviscid'],input_hashes={p.name:sha(p) for p in (folder/'coefficients.toml',folder/'wing_L.vtk',folder/'wing_R.vtk')})
baseline=native_metrics(BASE/'official_refinement/fine')
extra=[native_metrics(BASE/name) for name in ('tutorial_n10_s60_20261110','tutorial_n18_s60_20261111')]
dump(OUT/'existing_native.json',[baseline]+extra)
rows=[]
for nr in (10,18,26,34):
    if nr==18:
        rows.append(dict(baseline,reused=True));dump(OUT/'part2.json',rows);continue
    n=24*nr*36;mem=memory();required=int(1.5*8*n*n+2*1024**3)
    case=OUT/f'n{nr}_s36';case.mkdir()
    audit=dict(protocol,n_rfl=nr,n_span=36,expected_triangles=n,matrix_bytes=8*n*n,required_bytes=required,memory=mem)
    if min(mem['available'],mem['available_page'])<required:
        audit['status']='SKIPPED: memory gate';dump(case/'manifest.json',audit);rows.append(dict(n_rfl=nr,status=audit['status']));dump(OUT/'part2.json',rows);print(audit['status'],nr,mem,flush=True);continue
    audit['status']='running';dump(case/'manifest.json',audit)
    args=[str(Path.home()/'AppData/Local/Programs/Julia/julia-1.11.9/bin/julia.exe'),'--startup-file=no','--project='+str(ROOT/'analysis/flowpanel'),str(runner),str(case/'solution'),str(nr),'36']
    audit['command']=args;dump(case/'manifest.json',audit)
    print('RUN',nr,'matrix GB',8*n*n/1e9,'free GB',mem['available']/1e9,flush=True)
    with (case/'run.log').open('w') as log: result=subprocess.run(args,cwd=case,stdout=log,stderr=subprocess.STDOUT)
    audit['exit_code']=result.returncode;audit['status']='complete' if result.returncode==0 else 'failed';audit['finished']=datetime.datetime.now().astimezone().isoformat();dump(case/'manifest.json',audit)
    if result.returncode: rows.append(dict(n_rfl=nr,status='failed'));dump(OUT/'part2.json',rows);break
    row=native_metrics(case/'solution');assert row['triangles']==n;rows.append(row);dump(OUT/'part2.json',rows);print('DONE',row,flush=True)
print('FINISHED',OUT,flush=True)
