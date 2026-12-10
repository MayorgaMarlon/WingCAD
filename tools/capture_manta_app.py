"""Capture the real application for the illustrated technical guide."""
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from PySide6.QtWidgets import QApplication
from PySide6.QtGui import QPainter, QColor, QFont, QPen, QImage
from PySide6.QtCore import QPoint, QRect
from gui.main_window import MainWindow
from gui.analysis_view import AnalysisView

app=QApplication([])
window=MainWindow()
window.resize(1400,850)
window.show()
out=ROOT/'reports/illustrated_guide'
out.mkdir(parents=True,exist_ok=True)

def settle():
    for _ in range(8):
        app.processEvents()
        time.sleep(.04)

def capture(name, widgets, viewport=None):
    settle()
    pix=window.screen().grabWindow(int(window.winId()))
    painter=QPainter(pix)
    if viewport is not None:
        # Qt's native-window capture omits the OpenGL child on this system.
        # Capture that same child's framebuffer and restore it at its exact position.
        import vtk
        import numpy as np
        from vtk.util.numpy_support import vtk_to_numpy
        viewport.GetRenderWindow().Render()
        grab=vtk.vtkWindowToImageFilter()
        grab.SetInput(viewport.GetRenderWindow())
        grab.SetInputBufferTypeToRGB()
        grab.ReadFrontBufferOff()
        grab.Update()
        frame=grab.GetOutput()
        w,h,_=frame.GetDimensions()
        rgb=np.ascontiguousarray(vtk_to_numpy(frame.GetPointData().GetScalars()).reshape(h,w,3)[::-1])
        image=QImage(rgb.data,w,h,3*w,QImage.Format.Format_RGB888).copy()
        pos=viewport.mapTo(window,QPoint(0,0))
        painter.drawImage(QRect(pos,viewport.size()),image)
    painter.setFont(QFont('Times New Roman',11,QFont.Weight.Bold))
    for number,widget in enumerate(widgets,1):
        pos=widget.mapTo(window,QPoint(12,12))
        painter.setPen(QPen(QColor('white'),2))
        painter.setBrush(QColor('#155c98'))
        painter.drawEllipse(pos,12,12)
        painter.drawText(pos.x()-5,pos.y()+5,str(number))
    painter.end()
    pix.save(str(out/f'{name}.png'))
    print(name,flush=True)

settle()
window.aplicacion.abrir_proyecto(ROOT/'examples/02_manta_uav.wingcad')
window._restablecer_interfaz_documento()
window._actualizar_escena_documento()
panel=window.panel_mesh_tab
window.workspace_tabs.setCurrentWidget(panel)
panel.viewer=AnalysisView(panel)
panel.layout().addWidget(panel.viewer,1)
panel.viewer.load(ROOT/'exports/panel_meshes/examples/02_manta_uav/panels.vtk')
panel.status.setText('Manta UAV | 2,999 surface triangles | 2,856 ordered triangles | Mesh inspection')
settle()
import numpy as np
from vtk.util.numpy_support import vtk_to_numpy
v=panel.viewer
v.actor.GetProperty().SetColor(.79,.86,.90)
v.actor.GetProperty().SetEdgeColor(.08,.12,.16)
v.actor.GetProperty().SetLineWidth(1.2)
p=vtk_to_numpy(v.mapper.GetInput().GetPoints().GetData())
c=(p.min(axis=0)+p.max(axis=0))/2
cam=v.renderer.GetActiveCamera()
cam.SetFocalPoint(*c)
cam.SetPosition(*(c+np.array([-6,-4,7])))
cam.SetViewUp(0,0,1)
cam.ParallelProjectionOn()
v.fit()
d=np.array(cam.GetDirectionOfProjection())
right=np.cross(d,cam.GetViewUp());right/=np.linalg.norm(right)
up=np.cross(right,d)
r=p@right;u=p@up
shift=((r.min()+r.max())/2-c@right)*right+((u.min()+u.max())/2-c@up)*up
cam.SetFocalPoint(*(c+shift))
cam.SetPosition(*(np.array(cam.GetPosition())+shift))
w,h=v.widget.GetRenderWindow().GetSize()
cam.SetParallelScale(max(np.ptp(u)/2,np.ptp(r)/2/(w/h))*1.10)
v.renderer.ResetCameraClippingRange()
capture('Manta_mallado_app_ampliado',[],v.widget)
window.close()
