"""Results presentation tab; updated by the selected saved case."""
from pathlib import Path
import base64
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QWidget,QVBoxLayout,QTextBrowser,QPushButton,QFileDialog,QMessageBox
from core.results_overview import render_overview


class PresentationBrowser(QTextBrowser):
    def loadResource(self,kind,url):
        value=url.toString()
        if value.startswith('data:image/png;base64,'):
            return QImage.fromData(base64.b64decode(value.split(',',1)[1]))
        return super().loadResource(kind,url)


class ResultsOverview(QWidget):
    def __init__(self,parent=None):
        super().__init__(parent)
        layout=QVBoxLayout(self)
        self.browser=PresentationBrowser();layout.addWidget(self.browser,1)
        self.export=QPushButton('Export presentation (HTML)')
        self.export.clicked.connect(self.save);layout.addWidget(self.export)
        self.load(None)

    def load(self,case):
        self.content=render_overview(case)
        self.browser.setHtml(self.content)
        self.export.setEnabled(case is not None and (Path(case)/'results/coefficients.toml').exists())

    def save(self):
        filename,_=QFileDialog.getSaveFileName(self,'Export results presentation','WingCAD_results.html','HTML (*.html)')
        if filename:
            try:Path(filename).write_text(self.content,encoding='utf-8')
            except OSError as error:QMessageBox.warning(self,'Export',str(error))
