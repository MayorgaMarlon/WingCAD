"""Tutorial extraction for packaged native reference runs; no Julia/Qt/VTK runtime."""
import csv
import hashlib
import json
import numpy as np
import matplotlib.pyplot as plt


def extract(tri, cp, forces, cfg):
    ns,nc=cfg['span_intervals'],cfg['contour_intervals']
    centers=tri.mean(axis=1).reshape(2,ns,2*nc,3)
    values=cp.reshape(2,ns,2*nc)
    force=forces.reshape(2,ns,2*nc,3)
    # Packager retains original L/R cell order. Reject incompatible topology.
    assert np.all(centers[0,:,:,1]<0) and np.all(centers[1,:,:,1]>0)
    b=cfg['bref_m'];chord=cfg['sref_m2']/b
    alpha=np.deg2rad(cfg['aoa_deg'])
    drag=np.array([np.cos(alpha),0,np.sin(alpha)]);lift=np.cross(drag,[0,1,0])
    q=.5*cfg['density_kg_m3']*cfg['speed_mps']**2
    def section(eta):
        distances=abs(centers[1,:,:,1].mean(axis=1)-eta*b/2)
        j=len(distances)-1-np.argmin(distances[::-1])  # native <= tie handling
        p=centers[1,j].reshape(nc,2,3).mean(axis=1)
        v=values[1,j].reshape(nc,2).mean(axis=1)
        return (p[:,0]-p[:,0].min())/chord,v,float(p[:,1].mean()*2/b)
    loads=[]
    for side in range(2):
        y=centers[side,:,:,1].mean(axis=1)
        width=abs(np.gradient(y))  # native endpoint/central distance convention
        f=force[side].sum(axis=1)/width[:,None]
        loads.append(np.column_stack((2*y/b,f@lift/(q*chord),f@drag/(q*chord))))
    return section,loads


def generate(folder,cfg,tri,cp,forces):
    from analysis.flowpanel.plot_run import finish,decorate
    section,loads=extract(tri,cp,forces,cfg)
    output=folder/'results/plots';output.mkdir(exist_ok=True)
    def write(name,header,rows):
        with (output/name).open('w',newline='',encoding='utf-8') as stream:
            w=csv.writer(stream);w.writerow(header);w.writerows(rows)
    subtitle=f"FLOWPanel original reference | {cfg['panels']:,} panels | {cfg['speed_mps']:g} m/s | AoA {cfg['aoa_deg']:g} deg"
    records=[]
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True,sharey=True)
    for ax,eta in zip(axes.flat,[.041,.163,.245,.51]):
        x,v,actual=section(eta)
        ax.plot(x,v,color='#1676b8')
        ax.set(title=f'2y/b = {eta:g} (row {actual:.5f})',xlabel='x/c',ylabel='Cp',xlim=(-.05,1.05));decorate(ax)
        records.extend(zip(np.full(len(x),eta),np.full(len(x),actual),x,v))
    axes[0,0].invert_yaxis()
    finish(fig,'Pressure along the chord',subtitle,output/'pressure.png','Native tutorial: nearest row, triangle-pair averages, lines between samples')
    write('pressure.csv',['eta_requested','eta_actual','x_over_c','Cp'],records)
    records=[]
    fig,axes=plt.subplots(3,3,figsize=(13,10),sharex=True,sharey=True)
    for ax,eta in zip(axes.flat,[0,.04,.08,.16,.24,.51,.65,.9,.95]):
        x,v,actual=section(eta);n=len(v)//2
        xx=(x[:n]+x[::-1][:n])/2;delta=v[::-1][:n]-v[:n]
        ax.plot(xx,delta,color='#1676b8')
        ax.set(title=f'2y/b = {eta:g} (row {actual:.5f})',xlabel='x/c',ylabel='Delta Cp',xlim=(-.05,1.05));decorate(ax)
        records.extend(zip(np.full(n,eta),np.full(n,actual),xx,delta))
    axes[0,0].invert_yaxis()
    finish(fig,'Upper - lower pressure difference',subtitle,output/'delta_pressure.png','Native tutorial pairing of upper/lower samples; no fitted smoothing')
    write('delta_pressure.csv',['eta_requested','eta_actual','x_over_c','delta_Cp'],records)
    fig,axes=plt.subplots(1,2,figsize=(12,5.5))
    for ax,col,label in zip(axes,[1,2],['Sectional lift cl','Sectional pressure drag cd']):
        for p in loads:ax.plot(p[:,0],p[:,col],'o-',color='#1676b8',markersize=3)
        ax.set(xlabel='Span position 2y/b',ylabel=label,xlim=(-1,1));decorate(ax)
    finish(fig,'Spanwise pressure-force distribution',subtitle,output/'span_loading.png','Native tutorial: force per span using row-center spacing; not Trefftz drag')
    write('span_loading.csv',['eta','cl','cd'],np.vstack(loads))
    keys=['panels','speed_mps','aoa_deg','density_kg_m3','CL','CD_inviscid']
    write('coefficients.csv',keys,[[cfg[k] for k in keys]])
    note='Native tutorial extraction: nearest rows and triangle-pair averages. No experimental or comparison overlays. Convergence is not established.'
    manifest=dict(run=str(folder),title=subtitle,method=note,display_note=note,plot_style_version=3,
                  reference_data_used=True,experimental_data_used=False,reference_overlays_used=False,
                  source_sha256=hashlib.sha256((folder/'results/wing_C.vtk').read_bytes()).hexdigest(),
                  coefficients_sha256=hashlib.sha256((folder/'results/coefficients.toml').read_bytes()).hexdigest())
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(output,flush=True)
    return output
