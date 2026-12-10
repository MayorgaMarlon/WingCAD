"""Explicitly requested captures from the real WingCAD analysis widget."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from PySide6.QtWidgets import QApplication
from gui.analysis_view import AnalysisView

app = QApplication([])
view = AnalysisView()
view.setWindowTitle('WingCAD — article image export')
view.resize(1000,460)
view.show()
app.processEvents()
out = ROOT/'reports/app_panel_figures'
out.mkdir(parents=True,exist_ok=True)
for name in ['02_manta_uav','04_kestrel_twin_boom','05_orbit_box_wing']:
    view.load(ROOT/'exports/panel_meshes/examples'/name/'panels.vtk',False)
    camera = view.renderer.GetActiveCamera()
    bounds = view.actor.GetBounds()
    center = [(bounds[i]+bounds[i+1])/2 for i in (0,2,4)]
    length = max(bounds[i+1]-bounds[i] for i in (0,2,4))
    camera.SetFocalPoint(*center)
    camera.SetPosition(center[0]-length,center[1]-length,center[2]+.9*length)
    camera.SetViewUp(0,0,1)
    camera.ParallelProjectionOn()
    view.fit()
    camera.Zoom(1.7)
    app.processEvents()
    view.save_image(out/f'{name}.png')
    print(name,flush=True)
view.finalize()
view.close()
