"""Punto de entrada de la aplicación WingCAD."""

import os
import sys
import argparse
from pathlib import Path

os.environ.setdefault("QT_API", "pyside6")




def main():
    parser = argparse.ArgumentParser(description="Open WingCAD and optionally a saved simulation.")
    parser.add_argument('--project', type=Path)
    parser.add_argument('--case', type=Path, help='Saved case folder or case.toml')
    args = parser.parse_args()
    if args.project and not args.project.is_file():
        parser.error(f'Project not found: {args.project}')
    if args.case:
        args.case = args.case.parent if args.case.name == 'case.toml' else args.case
        if not (args.case / 'case.toml').is_file():
            parser.error(f'Case not found: {args.case}')
    from PySide6.QtWidgets import QApplication, QMessageBox
    from PySide6.QtCore import QTimer
    from gui.main_window import MainWindow

    aplicacion = QApplication(sys.argv)
    aplicacion.setApplicationName("WingCAD")
    aplicacion.setOrganizationName("WingCAD")

    ventana = MainWindow()
    ventana.show()

    def load_startup_files():
        try:
            if args.project:
                ventana.aplicacion.abrir_proyecto(str(args.project.resolve()))
                ventana._restablecer_interfaz_documento()
                ventana._actualizar_escena_documento()
                ventana.ajustar_vista()
            if args.case:
                ventana.workspace_tabs.setCurrentWidget(ventana.analysis_panel)
                ventana.analysis_panel.select_case(args.case.resolve())
                ventana.analysis_panel.view_results()
        except Exception as error:
            QMessageBox.critical(ventana, 'Unable to load startup files', str(error))

    if args.project or args.case:
        QTimer.singleShot(0, load_startup_files)

    return aplicacion.exec()


if __name__ == "__main__":
    sys.exit(main())
