"""Verify and partition the exact-mesh native/parent comparison, including quadratic Cp."""
from pathlib import Path
import csv,hashlib,json,sys,tomllib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_parent_surface import reconstruct
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare import B,C,Q,L,D
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

LABELS={
 'A_native':'Native FLOWPanel',
 'B_common_TE_force':'Same native gradient, common TE/force treatment',
 'C_triangle_LS':'Triangle LS gradient',
 'D_parent_strength_triangle_targets':'Parent solved strengths at triangle targets',
 'E_parent_targets_triangle_gradient':'Parent targets, unchanged triangle gradient (diagnostic)',
 'F_parent_gradient_common_TE':'Parent linear gradient, common triangle TE',
 'G_parent_linear':'Parent linear, parent TE averaging',
 'H_parent_quadratic':'Parent quadratic'}

def main():
    base,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=False)
    rows=[];changes=[];metrics=[];hashes={}
    for level in ('coarse','medium'):
        root=base/level;info=tomllib.loads((root/'stages.toml').read_text());assert info['complete'] and info['same_nodes_cells_normals_oriented_wake']
        source=Path(info['source']);cfg=info['conditions']
        for filename,digest in info['source_hashes'].items():
            path=source/filename;assert hashlib.sha256(path.read_bytes()).hexdigest()==digest;hashes[str(path)]=digest
        dest=out/level;dest.mkdir();reconstruct(root/'parent',dest)
        p=np.loadtxt(dest/'principal.csv',delimiter=',');direct=np.loadtxt(root/'parent/principal_direct.csv',delimiter=',')
        np.testing.assert_allclose(p,direct,atol=1e-8,rtol=0)
        nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
        tri=nodes[cells];centers=tri.mean(axis=1);av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
        et=2*abs(centers[:,1])/B;xc=(centers[:,0]-abs(centers[:,1]))/C
        region=np.full(len(cells),'interior',dtype=object)
        region[xc<.05]='leading';region[xc>.95]='trailing';region[et<.1]='root';region[et>.9]='tip'
        fields={};forces={}
        for stage in list(LABELS)[:5]:
            fields[stage]=np.loadtxt(root/stage/'cp.csv',delimiter=',')
            forces[stage]=np.loadtxt(root/stage/'force.csv',delimiter=',')
        # Verify native direct principal + gradient against original saved U (alias-safe).
        _,_,native=load_fields(source/'results/wing_C.vtk')
        nprincipal=np.loadtxt(root/'native_principal_at_tri.csv',delimiter=',')
        ngrad=np.loadtxt(root/'A_native/gradient.csv',delimiter=',')
        np.testing.assert_allclose(nprincipal+ngrad,native['U'],atol=1e-7,rtol=0)
        raw=np.repeat(np.loadtxt(dest/'legacy_cp_raw.csv',delimiter=','),2);common=raw.copy()
        edges={}
        for i,cell in enumerate(cells):
            for a,b in zip(cell,np.roll(cell,-1)):
                if max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-C))<1e-9:
                    edges.setdefault(tuple(sorted((a,b))),[]).append(i)
        assert len(edges)==2*cfg['span_intervals']
        for pair in edges.values():
            assert len(pair)==2;common[pair]=raw[pair].mean()
        fields['F_parent_gradient_common_TE']=common
        fields['G_parent_linear']=np.repeat(np.loadtxt(dest/'legacy_cp.csv',delimiter=','),2)
        fields['H_parent_quadratic']=np.repeat(np.loadtxt(dest/'quadratic_candidate_cp.csv',delimiter=','),2)
        for stage in list(LABELS)[5:]:forces[stage]=-Q*fields[stage][:,None]*av
        for stage in list(LABELS)[1:]:
            np.testing.assert_allclose(forces[stage],-Q*fields[stage][:,None]*av,atol=1e-8,rtol=0)
        values={}
        for stage in LABELS:
            f=forces[stage];values[stage]=[float(f.sum(axis=0)@axis/(Q*B*C)) for axis in (L,D)]
            rows.append(dict(level=level,triangles=len(cells),stage=stage,label=LABELS[stage],CL=values[stage][0],CD=values[stage][1],Cp_min=float(fields[stage].min())))
        nativecfg=tomllib.loads((source/'results/coefficients.toml').read_text())
        np.testing.assert_allclose(values['A_native'],[nativecfg['CL'],nativecfg['CD_inviscid']],atol=1e-10,rtol=0)
        for old,new in zip(list(LABELS),list(LABELS)[1:]):
            df=forces[new]-forces[old];regional={r:float(df[region==r].sum(axis=0)@D/(Q*B*C)) for r in ('root','tip','leading','trailing','interior')}
            np.testing.assert_allclose(sum(regional.values()),values[new][1]-values[old][1],atol=1e-12,rtol=0)
            changes.append(dict(level=level,old=old,new=new,delta_CL=values[new][0]-values[old][0],delta_CD=values[new][1]-values[old][1],**regional))
        for target in ('tri','parent'):
            a=np.loadtxt(root/f'native_principal_at_{target}.csv',delimiter=',');b=np.loadtxt(root/f'parent_principal_at_{target}.csv',delimiter=',')
            metrics.append(dict(level=level,targets=target,velocity_difference_vector_RMS=float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1)))),maximum_vector_difference=float(np.linalg.norm(a-b,axis=1).max())))
        for path in root.rglob('*.csv'):hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
        hashes[str(root/'stages.toml')]=hashlib.sha256((root/'stages.toml').read_bytes()).hexdigest()
    for filename,data in [('stages.csv',rows),('changes_by_region.csv',changes),('common_point_velocities.csv',metrics)]:
        with (out/filename).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
    summary=dict(stages=rows,changes=changes,common_targets=metrics,inputs_sha256=hashes,
        scope='Identical structured mesh within each resolution. Native FLOWPanel gradient/pressure/force treatment vs parent reconstruction. Two resolutions are diagnostic, not convergence-certified.',
        attribution='Sequential differences depend on path. C to D changes solved strengths (both unknown restriction and equation locations). E isolates evaluation location at fixed gradient, but is not a physical solver. F changes gradient, G changes parent TE averaging. No claim that individual contributions are independent physical errors.',
        regions='Disjoint centroid assignment: root eta<.1, tip eta>.9, remaining LE x/c<.05, TE x/c>.95, interior. All panel forces retained.')
    (out/'audit.json').write_text(json.dumps(summary,indent=2))
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    for ax,level in zip(axes,('coarse','medium')):
        selected=[r for r in rows if r['level']==level]
        ax.plot([r['stage'][0] for r in selected],[r['CD'] for r in selected],'o-')
        ax.set(title=level,xlabel='Diagnostic stage',ylabel='Inviscid CD');ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(out/'stage_drag.png',dpi=170);plt.close(fig)
    table=''.join(f"<tr><td>{r['level']}</td><td>{r['stage']}</td><td>{r['CL']:.7f}</td><td>{r['CD']:.7f}</td></tr>" for r in rows)
    labels=''.join(f'<li><b>{k[0]}</b>: {v}</li>' for k,v in LABELS.items())
    (out/'report.html').write_text('''<!doctype html><html lang="es"><meta charset="utf-8"><title>Misma malla: FLOWPanel nativo y paneles agrupados</title><style>body{font:18px system-ui;max-width:1250px;margin:35px auto;padding:0 15px}td,th{padding:9px;border-bottom:1px solid #ddd}img{max-width:100%}</style>
    <h1>Misma malla, dos discretizaciones y comparación por etapas</h1><p>Coordenadas, triángulos, normales y estela orientada idénticos dentro de cada resolución. 30 m/s, 4,2°, 1,225 kg/m³. Ambas semialas, raíz conectada y puntas abiertas.
    La malla estructurada común permite usar el tratamiento nativo de FLOWPanel sin alterar sus índices de borde de salida.</p><ul>'''+labels+'''</ul>
    <img src="stage_drag.png" alt="CD por etapas diagnósticas"><table><tr><th>Resolución</th><th>Etapa</th><th>CL</th><th>CD</th></tr>'''+table+'''</table>
    <p>Las etapas intermedias aíslan cambios numéricos; no son todas simulaciones físicas válidas. La atribución depende del orden y no separa de forma única las interacciones.
    Cambiar las intensidades resueltas incluye tanto agrupar incógnitas como cambiar la colocación de las ecuaciones.</p>
    <p>La comparación nativa usa esta malla común conectada, no la geometría y malla originales del tutorial. Dos resoluciones no certifican convergencia ni exactitud.
    No se recortan presiones ni se eliminan fuerzas. Regiones asignadas por centroide; sus contribuciones suman el cambio total.</p>
    <a href="changes_by_region.csv">Cambios de fuerza por región</a> · <a href="common_point_velocities.csv">Velocidades en puntos 3D idénticos</a> · <a href="audit.json">Auditoría y hashes</a></html>''',encoding='utf-8')
    print(json.dumps(dict(stages=rows,changes=changes,common_targets=metrics),indent=2))

if __name__=='__main__':main()
