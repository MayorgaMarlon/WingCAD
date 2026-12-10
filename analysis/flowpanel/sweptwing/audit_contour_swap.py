"""Continuous CAD/FITPACK contour audit and fixed-topology profile substitution."""
from pathlib import Path
import sys,json,shutil,hashlib
import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.optimize import brentq, minimize_scalar
from prepare_ordered import (ROOT,AeroApplication,BRepAlgoAPI_Section,BRepAdaptor_Curve,
    TopExp_Explorer,TopAbs_EDGE,TopoDS,gp_Pln,gp_Pnt,gp_Dir)
from reconstruct_pressure import load_fields

out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False)
data=np.loadtxt(ROOT/'data/airfoils/rae101.csv',delimiter=',',skiprows=1)
le=np.argmin(data[:,0]);spl={}
for side in (data[:le+1][::-1],data[le:]):
    spl[1 if side[:,1].mean()>0 else -1]=UnivariateSpline(side[:,0],side[:,1],k=5,s=1e-8)
app=AeroApplication();app.abrir_proyecto(ROOT/'examples/08_weber_swept_wing.wingcad')
cut=BRepAlgoAPI_Section(app.documento.objetos[0].shape,gp_Pln(gp_Pnt(0,622.3,0),gp_Dir(0,1,0)))
cut.Build();assert cut.IsDone();curves={};e=TopExp_Explorer(cut.Shape(),TopAbs_EDGE)
while e.More():
    c=BRepAdaptor_Curve(TopoDS.Edge_s(e.Current()));lo,hi=c.FirstParameter(),c.LastParameter()
    curves[1 if c.Value((lo+hi)/2).Z()>0 else -1]=c;e.Next()
def cad(x,sign):
    c=curves[sign];lo,hi=c.FirstParameter(),c.LastParameter()
    if x<=1e-12 or x>=1-1e-12:return min((c.Value(lo),c.Value(hi)),key=lambda p:abs(p.X()-622.3-x*497.84)).Z()/497.84
    t=brentq(lambda t:c.Value(t).X()-622.3-x*497.84,lo,hi,xtol=1e-12)
    return c.Value(t).Z()/497.84
# Validate the reconstructed FITPACK contour against actual native nodes.
n,_,_=load_fields(ROOT/'exports/flowpanel/weber/official_refinement/fine/wing_R.vtk')
x=(n[:,0]-abs(n[:,1]))/.49784;mask=(x>1e-8)&(x<1-1e-8)
err=max(abs(n[i,2]/.49784-spl[1 if n[i,2]>0 else -1](x[i])) for i in np.flatnonzero(mask))
assert err<1e-9,err
xs=np.linspace(0,1,4001);zs={s:np.array([cad(x,s) for x in xs]) for s in (-1,1)}
audit={'native_node_validation_max_error_mm':float(err*497.84),'distance_definition':'maximum vertical separation at equal x/c, not Hausdorff distance','profiles':{}}
for name,fn in [('WingCAD',cad),('tutorial',lambda x,s:float(spl[s](x)))]:
    thick=np.array([fn(x,1)-fn(x,-1) for x in xs]);i=int(thick.argmax())
    opt=minimize_scalar(lambda x:-(fn(x,1)-fn(x,-1)),bounds=(xs[max(i-1,0)],xs[min(i+1,len(xs)-1)]),method='bounded',options={'xatol':1e-12})
    audit['profiles'][name]={'maximum_thickness_mm':float(-opt.fun*497.84),'thickness_x_over_c':float(opt.x),
        'TE_upper_mm':[497.84,fn(1,1)*497.84],'TE_lower_mm':[497.84,fn(1,-1)*497.84]}
audit['maximum_vertical_deviation_mm']=max(float(np.max(abs(zs[s]-spl[s](xs)))*497.84) for s in (-1,1))
extrema=[]
for s in (-1,1):
    values=abs(zs[s]-spl[s](xs))
    peaks=np.flatnonzero((values[1:-1]>=values[:-2])&(values[1:-1]>=values[2:]))+1
    for i in peaks:
        optimum=minimize_scalar(lambda x:-abs(cad(x,s)-spl[s](x)),bounds=(xs[i-1],xs[i+1]),method='bounded',options={'xatol':1e-13})
        extrema.append((float(-optimum.fun*497.84),float(optimum.x),s))
audit['optimized_maximum_vertical_deviation_mm'],audit['deviation_x_over_c'],_=max(extrema)
np.savetxt(out/'contours.csv',np.column_stack((xs,zs[1]*497.84,zs[-1]*497.84,spl[1](xs)*497.84,spl[-1](xs)*497.84)),delimiter=',',header='x/c,CAD_upper_mm,CAD_lower_mm,tutorial_upper_mm,tutorial_lower_mm')
# Hold all x/y nodes and connectivity fixed; rediscretize the validated tutorial
# contour at those stations, including native shared upper LE/lower TE.
source=ROOT/'exports/flowpanel/weber/tip_cosine_20261110/c122_s36'
target=out/'tutorial_profile';target.mkdir()
nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');old=nodes.copy()
xx=(nodes[:,0]-abs(nodes[:,1]))/.49784
for i,x in enumerate(xx):
    nodes[i,2]=float(spl[1 if old[i,2]>=0 else -1](np.clip(x,0,1)))*.49784
    if x<1e-10:nodes[i,2]=float(spl[1](0))*.49784
    if x>1-1e-10:nodes[i,2]=float(spl[-1](1))*.49784
assert np.array_equal(nodes[:,:2],old[:,:2])
np.savetxt(target/'nodes_C.csv',nodes,delimiter=',',fmt='%.17g')
shutil.copyfile(source/'cells_C.csv',target/'cells_C.csv')
text=(source/'case.toml').read_text().replace('reference_nodes_used = false','reference_nodes_used = false\nreference_contour_used = true\nprofile_control_only = true')
text='\n'.join(line for line in text.splitlines() if not line.startswith(('maximum_sampled_node_CAD_distance_mm','first_chord_interval_mm')))+'\n'
(target/'case.toml').write_text(text)
audit['profiles']['tutorial']['shared_TE_mm']=[497.84,float(spl[-1](1)*497.84)]
audit['swap']={'source':str(source),'endpoint_convention':'Native tutorial upper LE/lower TE shared coordinates','connectivity_sha256':hashlib.sha256((source/'cells_C.csv').read_bytes()).hexdigest(),'max_node_z_change_mm':float(abs(nodes[:,2]-old[:,2]).max()*1000)}
(out/'audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
