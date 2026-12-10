"""Generate plots from ONE saved Weber run, without reference/experimental data."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from core.flowpanel_workflow import read_case, is_weber_case
from analysis.flowpanel.sweptwing.compare import read_vtk, section_samples, section_plot_segments, loading, B, C
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def connected_cell_steps(samples):
    """Join touching constant intervals vertically; retain real gaps as NaNs."""
    points=[];last=None
    for _,value,_,start,end in sorted(samples,key=lambda r:r[3]):
        if last is not None:
            if abs(start-last)>1e-9:
                points.append((np.nan,np.nan))
            else:
                start=last
        points.extend(((start,value),(end,value)));last=end
    return np.asarray(points)


def decorate(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(color='#dbe2ea',alpha=.65,linewidth=.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=3,color='#94a3b8')
    ax.axhline(0,color='#94a3b8',linewidth=.7,zorder=0)


def finish(fig, title, subtitle, path, note, legend=False):
    fig.suptitle(title,fontsize=11,fontweight='bold',x=.075,ha='left',y=.985,color='#15304d')
    fig.text(.075,.985-.40/fig.get_figheight(),subtitle,fontsize=11,color='#526277',va='top')
    if legend:
        handles,labels=fig.axes[0].get_legend_handles_labels()
        fig.legend(handles,labels,loc='upper right',bbox_to_anchor=(.97,.935),ncol=2,frameon=False,fontsize=11)
    fig.text(.075,.018,note,fontsize=11,color='#526277',wrap=True)
    fig.tight_layout(rect=(.02,.05,.99,.88 if legend else .92),h_pad=2,w_pad=2)
    fig.savefig(path,dpi=180,facecolor='white');plt.close(fig)


@plt.rc_context({'font.family':'serif','font.serif':['DejaVu Serif'],'font.size':11,'axes.titlesize':11,
                 'axes.labelsize':11,'xtick.labelsize':11,'ytick.labelsize':11,'legend.fontsize':11,'mathtext.fontset':'dejavuserif','axes.labelcolor':'#334155','xtick.color':'#475569',
                 'ytick.color':'#475569','lines.linewidth':1.5})
def generate(folder):
    folder=Path(folder).resolve()
    if not is_weber_case(read_case(folder)):
        raise ValueError('These section plots currently support the isolated Weber wing.')
    source=folder/'results/wing_C.vtk'
    coefficients=folder/'results/coefficients.toml'
    cfg=tomllib.loads(coefficients.read_text(encoding='utf-8'))
    assert np.isclose(cfg['bref_m'],B) and np.isclose(cfg['sref_m2'],B*C)
    tri,cp,forces=read_vtk(source)
    assert len(cp)==cfg['panels']
    alpha=np.deg2rad(cfg['aoa_deg'])
    drag=np.array([np.cos(alpha),0.,np.sin(alpha)]);lift=np.cross(drag,[0,1,0])
    q=.5*cfg['density_kg_m3']*cfg['speed_mps']**2
    for key,direction in [('CL',lift),('CD_inviscid',drag)]:
        assert np.isclose(forces.sum(axis=0)@direction/(q*cfg['sref_m2']),cfg[key],rtol=1e-7,atol=1e-10)
    if cfg.get('reference_case'):
        from analysis.flowpanel.plot_reference import generate as generate_reference
        return generate_reference(folder,cfg,tri,cp,forces)
    output=folder/'results/plots';output.mkdir(exist_ok=True)
    def write(name,header,rows):
        with (output/name).open('w',newline='',encoding='utf-8') as f:
            w=csv.writer(f);w.writerow(header);w.writerows(rows)
    origin='FLOWPanel original reference' if cfg.get('reference_case') else 'WingCAD'
    subtitle=f"{origin} | {cfg['panels']:,} panels | {cfg['speed_mps']:g} m/s | AoA {cfg['aoa_deg']:g} deg"
    records=[];cell_records=[];centers=tri.mean(axis=1)
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True,sharey=True)
    for ax,eta in zip(axes.flat,(.041,.163,.245,.510)):
        for surface,points in zip(('Upper surface','Lower surface'),section_samples(tri,cp,eta)):
            assert len(points)>0
            segments=connected_cell_steps(points)
            ax.plot(segments[:,0],segments[:,1],label=surface,
                    color='#1676b8' if surface=='Upper surface' else '#d56822',lw=1.3)
            records.extend((eta,surface,x,v) for x,v in points[:,:2])
            for x,v,cell,start,end in points:
                cell=int(cell);center=centers[cell]
                cell_records.append((eta,surface,cell,start,end,x,v,
                    (center[0]-abs(center[1]))/C,2*center[1]/B))
        ax.set(title=f'Span station  2y/b = {eta:g}',xlabel='Chord position  x/c',ylabel=r'$C_p$',xlim=(0,1));decorate(ax)
    axes[0,0].invert_yaxis()
    finish(fig,'Pressure along the chord',subtitle,output/'pressure.png',
           'Constant panel values · Vertical joins show cell boundaries · No smoothing',legend=True)
    write('pressure.csv',['eta','surface','x_over_c','Cp'],records)
    write('pressure_cells.csv',['eta_requested','surface','cell_zero_based','segment_start_x_c',
          'segment_end_x_c','segment_midpoint_x_c','Cp','centroid_x_c','centroid_eta'],cell_records)
    fig,axes=plt.subplots(3,3,figsize=(13,10),sharex=True,sharey=True)
    centers=tri.mean(axis=1);x=np.linspace(.001,.999,300);records=[]
    for ax,eta in zip(axes.flat,(0.,.04,.08,.16,.24,.51,.65,.9,.95)):
        values=[]
        for sign in (1,-1):
            mask=(centers[:,1]>0)&(centers[:,2]*sign>0)
            values.append(sample_panels(tri[mask],cp[mask],x,np.full_like(x,max(eta,1e-7))))
        assert np.isfinite(values).all()
        delta=values[0]-values[1]
        ax.plot(x,delta,color='#1676b8',lw=1.2,drawstyle='steps-mid')
        records.extend((eta,a,u,l,u-l) for a,u,l in zip(x,*values))
        ax.set(title=f'2y/b = {eta:g}',xlabel='Chord position  x/c',ylabel=r'$\Delta C_p$',xlim=(0,1));decorate(ax)
    axes[0,0].invert_yaxis()
    finish(fig,'Upper − lower pressure difference',subtitle,output/'delta_pressure.png',
           'ΔCp = Cp upper − Cp lower · Steps at sampled x/c positions · No smoothing')
    write('delta_pressure.csv',['eta','x_over_c','Cp_upper','Cp_lower','delta_Cp'],records)
    edges=np.linspace(-B/2,B/2,31);edges[0]-=1e-9;edges[-1]+=1e-9
    loads=loading(tri,forces,edges,lift=lift,drag=drag,dynamic_pressure=q,chord=C)
    eta=(edges[:-1]+edges[1:])/B
    for j,key in enumerate(('CL','CD_inviscid')):
        assert np.isclose(np.sum(loads[:,j]*np.diff(edges)*C)/cfg['sref_m2'],cfg[key],rtol=1e-7,atol=1e-10)
    fig,axes=plt.subplots(1,2,figsize=(12,5.5))
    for j,(ax,label) in enumerate(zip(axes,('Sectional lift cl','Sectional inviscid drag cd'))):
        ax.plot(eta,loads[:,j],'o-',markersize=3.5,color='#1676b8',markerfacecolor='white')
        ax.set(xlabel='Span position  2y/b',ylabel=r'$c_l$' if j==0 else r'$c_d$',
               title='Sectional lift' if j==0 else 'Sectional drag from pressure',xlim=(-1,1));decorate(ax)
    if np.min(loads[:,0])>=0:axes[0].set_ylim(bottom=0)
    finish(fig,'Spanwise pressure-force distribution',subtitle,output/'span_loading.png',
           '30 spanwise bands · Pressure integration, not Trefftz drag · Lines connect band averages')
    write('span_loading.csv',['y_lower_m','y_upper_m','eta','cl','cd'],
          [(lo,hi,e,a,b) for lo,hi,e,(a,b) in zip(edges[:-1],edges[1:],eta,loads)])
    write('coefficients.csv',['panels','speed_mps','aoa_deg','density_kg_m3','CL','CD_inviscid'],
          [[cfg[k] for k in ('panels','speed_mps','aoa_deg','density_kg_m3','CL','CD_inviscid')]])
    manifest=dict(run=str(folder),title=subtitle,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        coefficients_sha256=hashlib.sha256(coefficients.read_bytes()).hexdigest(),
        reference_data_used=bool(cfg.get('reference_case')),experimental_data_used=False,
        reference_overlays_used=False,
        plot_style_version=2,
        method='Raw constant panel Cp over actual cut intervals with vertical joins at touching boundaries; true gaps retained. pressure_cells.csv records actual centroid coordinates and cell IDs. Delta Cp uses step rendering of unchanged samples at common x/c; root sampled at eta=1e-7. Span loads conserve saved pressure forces (not Trefftz). No clipping or smoothing.')
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(output,flush=True)
    return output


if __name__=='__main__':generate(Path(sys.argv[1]))
