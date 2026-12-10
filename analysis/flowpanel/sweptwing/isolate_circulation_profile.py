"""Frozen circulation comparisons and actual section-coordinate audit."""
from pathlib import Path
import json,sys,tomllib,hashlib
import numpy as np
from scipy.interpolate import PchipInterpolator
from wake_forces import wake_trace,trefftz
from reconstruct_pressure import load_fields
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[3]; BASE=ROOT/'exports/flowpanel/weber'
HASHES={}
def track(p):
    HASHES[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def read(p):return np.loadtxt(track(p),delimiter=',')
def config(p):return tomllib.loads(track(p).read_text())
def distribution(nodes,cells,gamma,cfg):
    cfg=dict(cfg,wake_segments=2*cfg['span_intervals'])
    boundary,trace,g= wake_trace(nodes,cells,{'Gamma':gamma},cfg)
    cl,cd=trefftz(trace,g,cfg['speed_mps'],cfg['sref_m2'])
    return dict(y=boundary[:,1],gamma=g,CL_wake=cl,CD_trefftz=cd)
def comparison(a,b):
    # Integrate exact piecewise-constant fields on union of span boundaries.
    edges=np.unique(np.r_[a['y'],b['y']]);mid=(edges[1:]+edges[:-1])/2;w=np.diff(edges)
    def sample(d):
        ids=np.searchsorted(d['y'],mid,side='right')-1
        assert np.all((ids>=0)&(ids<len(d['gamma'])))
        return d['gamma'][ids]
    x,z=sample(a),sample(b);scale=np.sum(w*x*z)/np.sum(w*x*x);r=z-scale*x
    rms=lambda v,mask:float(np.sqrt(np.sum(w[mask]*v[mask]**2)/np.sum(w[mask])))
    full=np.ones(len(w),bool);tip=abs(mid)> .9*1.2446
    return dict(scale_candidate_over_reference=float(scale),CL_wake_relative_difference_percent=100*(b['CL_wake']/a['CL_wake']-1),
                raw_relative_L2=float(np.sqrt(np.sum(w*(z-x)**2)/np.sum(w*x*x))),
                shape_residual_relative_L2=float(np.sqrt(np.sum(w*r*r)/np.sum(w*z*z))),
                tip_shape_RMS=rms(r,tip),interior_shape_RMS=rms(r,~tip),
                tip_fraction_of_shape_squared_error=float(np.sum(w[tip]*r[tip]**2)/np.sum(w*r*r)))

def official(level):
    folder=BASE/'official_refinement'/level;cfg=config(folder/'coefficients.toml')
    cfg.update(bref_m=2.4892,sref_m2=2.4892*.49784)
    halves=[load_fields(track(folder/f'wing_{side}.vtk')) for side in ('L','R')]
    for n,c,f in halves:
        t=n[c];sgn=np.sign(np.median(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])[:,2]*t.mean(axis=1)[:,2]))
        assert sgn in (-1,1)
        if sgn<0:c[:]=c[:,[0,2,1]];f['Gamma']*=-1
    nodes=np.vstack([h[0] for h in halves]);cells=np.vstack((halves[0][1],halves[1][1]+len(halves[0][0])))
    _,idx,inv=np.unique(np.round(nodes,11),axis=0,return_index=True,return_inverse=True)
    return distribution(nodes[idx],inv[cells],np.concatenate([h[2]['Gamma'] for h in halves]),cfg),halves[0][0]

def section(nodes):
    y=np.unique(nodes[:,1]);station=y[np.argmin(abs(y-.6223))]
    if station==0:station=y[len(y)//3]
    n=nodes[abs(nodes[:,1]-station)<1e-10]
    # Remove duplicate coordinates but retain both surfaces.
    return np.unique(np.round(np.column_stack(((n[:,0]-abs(station))/.49784,n[:,2]/.49784)),13),axis=0)
def sides(s):
    # The symmetric RAE section has tiny tutorial endpoint offsets.
    end=(s[:,0]==s[:,0].min())|(s[:,0]==s[:,0].max())
    return [s[(s[:,1]>=-1e-12)|end],s[(s[:,1]<=1e-12)|end]]
def curvature(s):
    s=s[np.argsort(s[:,0])];a=s[1:-1]-s[:-2];b=s[2:]-s[1:-1];c=s[2:]-s[:-2]
    cross=a[:,0]*b[:,1]-a[:,1]*b[:,0]
    k=2*abs(cross)/(np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1)*np.linalg.norm(c,axis=1))
    return s[1:-1,0],k

def main():
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False)
    pairs={};curves={}
    for level,folder in [('coarse',BASE/'native_parent_stages_20261102_verified/coarse'),('medium',BASE/'native_parent_stages_20261102_verified/medium'),('fine',BASE/'frozen_reconstruction_fine_20261105/fine')]:
        audit=config(folder/'stages.toml');assert audit['same_nodes_cells_normals_oriented_wake']
        for f,h in audit['source_hashes'].items():assert hashlib.sha256((folder/'native'/f).read_bytes()).hexdigest()==h
        cfg=config(folder/'native/case.toml');nodes=read(folder/'native/nodes_C.csv');cells=read(folder/'native/cells_C.csv').astype(int)-1
        a=distribution(nodes,cells,read(folder/'native_gamma.csv'),cfg)
        b=distribution(nodes,cells,read(folder/'parent_gamma_expanded.csv'),cfg)
        pairs[level]=comparison(a,b);curves[level]=(a,b)
    tutorial,tutorial_nodes=official('fine')
    folder=BASE/'tip_cosine_solved_20261110/c122_s81';audit=config(folder/'audit.toml');source=Path(audit['source'])
    for f,h in audit['source_hashes'].items():assert hashlib.sha256((source/f).read_bytes()).hexdigest()==h
    cfg=config(source/'case.toml');nodes=read(source/'nodes_C.csv');cells=read(source/'cells_C.csv').astype(int)-1
    wing=distribution(nodes,cells,np.repeat(read(folder/'gamma.csv'),2),cfg)
    native_comparison=comparison(tutorial,wing)
    fig,axes=plt.subplots(1,2,figsize=(12,4),constrained_layout=True)
    for ax,(a,b),title in [(axes[0],curves['fine'],'Identical CAD mesh: native triangles / grouped'),(axes[1],(tutorial,wing),'Independent meshes: tutorial / WingCAD cosine')]:
        for d,label in [(a,'Reference'),(b,'WingCAD grouped')]:
            ax.stairs(d['gamma'],d['y']/1.2446,label=label)
        ax.set(xlabel='2y/b',ylabel='Circulation (m²/s)',title=title);ax.legend();ax.grid(alpha=.3)
    fig.savefig(out/'circulation.png',dpi=160);plt.close(fig)
    for label,d in [('tutorial_fine',tutorial),('wingcad_cosine',wing)]:
        np.savetxt(out/(label+'_circulation.csv'),np.column_stack((d['y'][:-1],d['y'][1:],d['gamma'])),delimiter=',',header='y_start_m,y_end_m,Gamma_m2_s',comments='')
    original=ROOT/'data/airfoils/rae101.csv';reference=Path('C:/Users/PERSONAL/.julia/packages/FLOWPanel/mJsRb/examples/data/airfoil-rae101.csv')
    track(original);track(reference)
    da=np.loadtxt(original,delimiter=',',skiprows=1);db=np.loadtxt(reference,delimiter=',',skiprows=1)
    np.testing.assert_array_equal(da,db)
    sections={'WingCAD actual mesh':section(nodes),'Tutorial actual mesh':section(tutorial_nodes)}
    x=np.linspace(.002,.998,1000);profile={};curves_z={}
    fig,axes=plt.subplots(2,1,figsize=(10,7),constrained_layout=True)
    for name,s in sections.items():
        np.savetxt(out/(name.split()[0]+'_section.csv'),s,delimiter=',',header='x_over_c,z_over_c',comments='')
        zs=[]
        for side in sides(s):
            side=side[np.argsort(side[:,0])];assert np.all(np.diff(side[:,0])>0)
            assert side[0,0]<=min(x) and side[-1,0]>=max(x)
            zs.append(PchipInterpolator(side[:,0],side[:,1],extrapolate=False)(x))
            axes[0].plot(side[:,0],side[:,1],label=name if len(zs)==1 else None)
            xx,kk=curvature(side);mask=(xx>.01)&(xx<.99)
            axes[1].plot(xx[mask],kk[mask],label=name if len(zs)==1 else None)
        thickness=zs[0]-zs[1];curves_z[name]=np.array(zs)
        te=s[s[:,0]>.999999]
        profile[name]=dict(max_thickness_ratio=float(max(thickness)),x_at_max_thickness=float(x[np.argmax(thickness)]),
                           max_abs_camber=float(max(abs((zs[0]+zs[1])/2))),TE_coordinates=te.tolist())
    axes[0].set(xlabel='x/c',ylabel='z/c',title='Coordinates sampled from actual geometry meshes')
    axes[1].set(xlabel='x/c',ylabel='Discrete curvature × chord',title='Three-point curvature; sampling-dependent, not exact spline curvature',yscale='log')
    for ax in axes:ax.grid(alpha=.3);ax.legend()
    fig.savefig(out/'profiles.png',dpi=160);plt.close(fig)
    diff=curves_z['WingCAD actual mesh']-curves_z['Tutorial actual mesh']
    profile['comparison']=dict(raw_input_tables_identical=True,max_interpolated_z_difference_over_c=float(np.max(abs(diff))),
        rms_interpolated_z_difference_over_c=float(np.sqrt(np.mean(diff**2))),domain='0.002 <= x/c <= 0.998; PCHIP diagnostic only; includes mesh sampling differences')
    result=dict(same_mesh=pairs,independent_mesh=native_comparison,profiles=profile,inputs_sha256=HASHES,
        scope='Scale fitting is diagnostic only, no gamma/CL/CD renormalization. Common mesh cases compare native and grouped methods on WingCAD CAD, not official geometry. Independent tutorial comparison uses exact piecewise union integration, not identical original nodes.')
    (out/'audit.json').write_text(json.dumps(result,indent=2))
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px sans-serif;margin:35px}img{max-width:100%}pre{white-space:pre-wrap}</style><h1>Circulación y perfil: separación de diferencias</h1><p>'+result['scope']+'</p><img src="circulation.png"><img src="profiles.png"><pre>'+json.dumps({k:v for k,v in result.items() if k!='inputs_sha256'},indent=2)+'</pre>',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='inputs_sha256'},indent=2))
if __name__=='__main__':main()
