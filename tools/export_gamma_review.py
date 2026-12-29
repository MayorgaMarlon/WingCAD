"""Export native-span circulation and tutorial widths from saved solutions."""
from pathlib import Path
import sys, tomllib, hashlib, json, shutil, zipfile
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis/flowpanel/sweptwing'))
from reconstruct_pressure import load_fields
from wake_forces import wake_trace, trefftz
BASE=ROOT/'exports/flowpanel/weber'
OUT=ROOT/'reports/gamma_review_20261210';OUT.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
metadata={}

def export(name,n,c,g,cfg):
    cfg=dict(cfg,wake_segments=2*cfg['span_intervals'])
    boundary,trace,gamma=wake_trace(n,c,{'Gamma':g},cfg)
    y=boundary[:,1];mid=(y[1:]+y[:-1])/2
    data=np.column_stack((np.arange(1,len(gamma)+1),y[:-1],y[1:],mid,2*mid/cfg['bref_m'],np.diff(y),gamma))
    np.savetxt(OUT/(name+'.csv'),data,delimiter=',',fmt=['%d']+['%.16g']*6,
       header='strip,y_start_m,y_end_m,y_mid_m,eta_2y_over_b,dy_m,Gamma_m2_per_s',comments='')
    cl,cd=trefftz(trace,gamma,cfg['speed_mps'],cfg['sref_m2'])
    metadata[name]=dict(CL_wake=cl,CD_trefftz=cd,span_strips=len(gamma),speed_mps=cfg['speed_mps'],aoa_deg=cfg['aoa_deg'])
    return boundary,gamma

saved=BASE/'tip_cosine_solved_20261110/c122_s81'
audit=tomllib.loads((saved/'audit.toml').read_text());source=Path(audit['source'])
assert audit['complete']
for name,digest in audit['source_hashes'].items():assert sha(source/name)==digest
cfg=tomllib.loads((source/'case.toml').read_text())
n=np.loadtxt(source/'nodes_C.csv',delimiter=',');c=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
g=np.repeat(np.loadtxt(saved/'gamma.csv',delimiter=','),2)
export('Gamma_WingCAD_c122_s81_cosine',n,c,g,cfg)
metadata['WingCAD_source']=str(saved)
metadata['WingCAD_solver_hash_saved']=audit['solver_source_sha256']
solver=ROOT/'analysis/flowpanel/sweptwing/solve_parent_panels.jl'
metadata['WingCAD_solver_hash_current']=sha(solver)
shutil.copy2(solver,OUT/solver.name)

folder=BASE/'tutorial_n18_s60_20261111'
cfg=tomllib.loads((folder/'coefficients.toml').read_text())
halves=[];signs={}
for side in ('L','R'):
    n,c,f=load_fields(folder/f'wing_{side}.vtk')
    tri=n[c]
    sign=np.sign(np.median(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])[:,2]*tri.mean(axis=1)[:,2]))
    assert sign in (-1,1)
    signs[side]=float(sign)
    if sign<0:c=c[:,[0,2,1]];f['Gamma']=-f['Gamma']
    halves.append((n,c,f))
n=np.vstack([h[0] for h in halves]);c=np.vstack((halves[0][1],halves[1][1]+len(halves[0][0])))
_,idx,inv=np.unique(np.round(n,11),axis=0,return_index=True,return_inverse=True)
y,g=export('Gamma_FLOWPanel_18x60',n[idx],inv[c],np.concatenate([h[2]['Gamma'] for h in halves]),cfg)
y=y[:,1];positive=y[y>=-1e-10];positive[0]=0
assert len(positive)==61 and np.all(np.diff(positive)>0)
width=np.diff(positive)*1000
np.testing.assert_allclose(-y[y<=1e-10][::-1],positive,atol=1e-10)
np.savetxt(OUT/'FLOWPanel_18x60_span_widths_root_to_tip.csv',
 np.column_stack((np.arange(1,61),positive[:-1]*1000,positive[1:]*1000,width)),delimiter=',',
 fmt=['%d','%.10f','%.10f','%.10f'],header='row_from_root,y_inner_mm,y_outer_mm,span_width_mm',comments='')
native=Path.home()/'.julia/packages/FLOWPanel/mJsRb/examples/sweptwing.jl'
assert sha(native)==cfg['official_source_sha256']
metadata.update(tutorial_source=str(folder),native_winding_signs=signs,
 tutorial_original_source_sha256=sha(native),tutorial_span_width_min_mm=float(width.min()),
 tutorial_span_width_max_mm=float(width.max()),tutorial_first_root_width_mm=float(width[0]),
 tutorial_last_tip_width_mm=float(width[-1]),CPoffset=dict(WingCAD_body=1e-14,
 WingCAD_actual_parent_center_displacement=0.,tutorial_left=1e-14,tutorial_right=-1e-14))
np.testing.assert_allclose(metadata['Gamma_FLOWPanel_18x60']['CL_wake'],.27855254643643246,atol=1e-10)
np.testing.assert_allclose(metadata['Gamma_WingCAD_c122_s81_cosine']['CD_trefftz'],.00483023261,atol=1e-10)
(OUT/'metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
(OUT/'LEEME.txt').write_text('''DATOS PARA REVISAR CIRCULACIÓN Y PUNTOS DE CONTROL

WingCAD: c122_s81, distribución coseno, 79.056 triángulos, paneles agrupados.
Tutorial: n_rfl=18, n_span=60, 25.920 triángulos.
Ambos: 30 m/s, 4,2 grados, densidad 1,225 kg/m3, envergadura 2,4892 m.

Los CSV Gamma contienen la circulación ligada equivalente por franja de estela:
salto de intensidad inferior menos superior en el borde de salida, con normales
normalizadas hacia fuera. No son las incógnitas Gamma de cada panel superficial.
Unidades m2/s. Se exporta el ala completa con y creciente; eta = 2y/b.
Cada valor es constante en [y_start_m, y_end_m]. No se interpoló ni suavizó.
WingCAD tiene 162 franjas; tutorial 120. Para comparar usar los límites físicos,
no emparejar filas por índice. La mitad derecha del tutorial tiene orientación
nativa invertida: se invirtieron conectividad y signo de intensidad conjuntamente.

El CSV de anchos contiene 60 filas de la semiala derecha, de raíz a punta.
La semiala izquierda tiene los mismos anchos por reflexión. Son distancias en y,
no longitudes sobre la línea barrida del borde de salida.

CPoffset:
- Tutorial izquierdo: +1e-14; derecho: -1e-14 por normales nativas invertidas.
- WingCAD agrupado: el objeto se construye con +1e-14, PERO la matriz y las
  velocidades se evalúan directamente en centers (promedio de cuatro vértices),
  sin desplazamiento normal. El desplazamiento efectivo de colocación es cero.
  No interpretar el parámetro del constructor como desplazamiento usado allí.
- En la ruta nativa el desplazamiento normal es CPoffset multiplicado por
  la longitud característica del panel; no es directamente una distancia en m.

solve_parent_panels.jl es el archivo actual completo. metadata.json conserva
los hashes del solucionador actual y del usado en la ejecución guardada para
que pueda detectarse una revisión diferente. Los hashes de malla se verificaron
antes de extraer; la fuente nativa instalada coincide con el hash de la ejecución.
No se ejecutaron simulaciones nuevas ni se modificaron los datos originales.
''',encoding='utf-8')
with zipfile.ZipFile(ROOT/'reports/WingCAD_FLOWPanel_Gamma_review.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in OUT.iterdir():z.write(p,p.name)
print(json.dumps(metadata,indent=2))
