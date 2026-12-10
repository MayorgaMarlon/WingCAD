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
window.renderer.SetBackground(1,1,1)
window.renderer.SetBackground2(1,1,1)
window.vista_isometrica()
window.ajustar_vista()
capture('01_design',[window.boton_abrir_proyecto,window.boton_nueva_ala,
                     window.arbol_documento,window.boton_guardar_proyecto],window.visualizador)
panel=window.panel_mesh_tab
window.workspace_tabs.setCurrentWidget(panel)
panel.viewer=AnalysisView(panel)
panel.layout().addWidget(panel.viewer,1)
panel.viewer.load(ROOT/'exports/panel_meshes/examples/02_manta_uav/panels.vtk')
panel.status.setText('Manta UAV | 2,999 surface triangles | 2,856 ordered triangles | Mesh inspection')
camera=panel.viewer.renderer.GetActiveCamera()
camera.SetPosition(-6,-6,5)
camera.SetViewUp(0,0,1)
panel.viewer.fit()
capture('02_panels',[panel.level,panel.generate,panel.viewer.edges],panel.viewer.widget)
window.workspace_tabs.setCurrentWidget(window.analysis_panel)
window.analysis_panel.tabs.setCurrentWidget(window.analysis_panel.setup_page)
window.analysis_panel.refresh_layout()
capture('03_analysis',[window.analysis_panel.prepare_button,window.analysis_panel.configure_button,
                       window.analysis_panel.run_button,window.analysis_panel.result_button,
                       window.analysis_panel.plots_button])
window.close()
