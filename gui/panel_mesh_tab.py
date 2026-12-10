"""Generic mesh review, deliberately separate from solver-ready cases."""
import json
import sys
from pathlib import Path
from uuid import uuid4
from PySide6.QtCore import QProcess
from PySide6.QtWidgets import QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QComboBox, QPlainTextEdit

ROOT = Path(__file__).resolve().parents[1]


class PanelMeshTab(QWidget):
    def __init__(self, application, parent=None):
        super().__init__(parent)
        self.application = application
        self.viewer = None
        layout = QVBoxLayout(self)
        heading = QLabel('Surface panel meshing')
        heading.setProperty('role', 'heading')
        layout.addWidget(heading)
        note = QLabel('Ordered surface panels for all CAD examples. Apply geometry edits first. '
                      'Independent component meshes; intersections and wakes are not prepared for simulation. '
                      'Closures may use unstructured triangles. No pressure results are generated here.')
        note.setWordWrap(True)
        note.setProperty('role', 'hint')
        layout.addWidget(note)
        bar = QHBoxLayout()
        self.level = QComboBox()
        self.level.addItems(['coarse','medium','fine'])
        self.level.setToolTip('Coarse: quick inspection. Medium: more detail. Fine: denser surface panels.')
        self.generate = QPushButton('Generate surface panels')
        self.generate.setProperty('role', 'primary')
        self.cancel = QPushButton('Cancel')
        self.cancel.setEnabled(False)
        bar.addWidget(QLabel('Resolution'))
        for widget in (self.level,self.generate,self.cancel):
            bar.addWidget(widget)
        bar.addStretch()
        layout.addLayout(bar)
        self.status = QLabel('No panel mesh generated.')
        self.status.setWordWrap(True)
        self.status.setProperty('role', 'status')
        layout.addWidget(self.status)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumHeight(100)
        layout.addWidget(self.log)
        self.process = QProcess(self)
        self.process.setWorkingDirectory(str(ROOT))
        self.process.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.process.readyReadStandardOutput.connect(self.output)
        self.process.finished.connect(self.finished)
        self.process.errorOccurred.connect(self.failed)
        self.generate.clicked.connect(self.start)
        self.cancel.clicked.connect(self.stop)

    def start(self):
        if not self.application.documento.objetos:
            self.status.setText('Open a CAD project first.')
            return
        self.folder = ROOT/'exports/panel_meshes'/uuid4().hex
        self.folder.mkdir(parents=True)
        data = dict(formato='WingCAD',version=1,documento=dict(
            nombre=self.application.documento.nombre,
            objetos=[self.application._serializar_objeto(o) for o in self.application.documento.objetos]))
        snapshot = self.folder/'source.wingcad'
        snapshot.write_text(json.dumps(data,ensure_ascii=False),encoding='utf-8')
        self.cancelled = False
        self.generate.setEnabled(False)
        self.level.setEnabled(False)
        self.cancel.setEnabled(True)
        self.log.clear()
        self.status.setText('Generating panels from the saved snapshot…')
        self.process.start(sys.executable,[str(ROOT/'tools/prepare_panel_mesh.py'),str(snapshot),
                                           str(self.folder),'--resolution',self.level.currentText()])

    def output(self):
        self.log.insertPlainText(bytes(self.process.readAllStandardOutput()).decode('utf-8',errors='replace'))

    def stop(self):
        self.cancelled = True
        self.process.kill()

    def failed(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self.finished(-1)

    def finished(self, code, *_):
        self.output()
        self.generate.setEnabled(True)
        self.level.setEnabled(True)
        self.cancel.setEnabled(False)
        if self.cancelled or code != 0:
            self.status.setText('Mesh cancelled.' if self.cancelled else 'Mesh generation failed. See task log.')
            return
        try:
            report = json.loads((self.folder/'mesh.json').read_text())
            if self.viewer is None:
                from gui.analysis_view import AnalysisView
                self.viewer = AnalysisView(self)
                self.layout().addWidget(self.viewer,1)
            self.viewer.load(self.folder/'panels.vtk',pressure=False)
            self.status.setText(f"Saved snapshot: {report['triangles']:,} triangles; "
                                f"{report['ordered_triangles']:,} ordered. {self.folder}\n"
                                'Regenerate after changing the project or geometry. Mesh review only.')
        except Exception as exc:
            self.status.setText(f'Mesh saved, but preview could not be opened: {exc}')

    def finalize(self):
        if self.process.state() != QProcess.ProcessState.NotRunning:
            self.process.kill()
            self.process.waitForFinished(3000)
        if self.viewer is not None:
            self.viewer.finalize()
