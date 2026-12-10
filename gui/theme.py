"""Shared visual language. Importing this module does not initialize Qt."""

STYLESHEET = """
QWidget { font-family: 'Segoe UI'; font-size: 10pt; color: #203247; }
QMainWindow, QScrollArea, QScrollArea > QWidget > QWidget { background: #f3f6fa; }
QGroupBox { background: #ffffff; border: 1px solid #dbe3ed; border-radius: 8px;
    margin-top: 16px; padding: 14px 10px 10px; font-weight: 600; }
QGroupBox::title { subcontrol-origin: margin; left: 12px; padding: 0 5px; color: #425a73; }
QPushButton { background: #ffffff; border: 1px solid #ccd8e5; border-radius: 5px;
    padding: 7px 10px; min-height: 18px; }
QPushButton:hover { background: #edf4fc; border-color: #699acf; }
QPushButton:pressed, QPushButton:checked { background: #dceafa; border-color: #3079bd; }
QPushButton:focus { border: 2px solid #3079bd; }
QPushButton[role="primary"] { background: #2168a6; border-color: #2168a6; color: white; font-weight: 600; }
QPushButton[role="primary"]:hover { background: #18558b; }
QPushButton[role="danger"] { color: #a73333; }
QPushButton:disabled { background: #f2f4f7; color: #8793a1; border-color: #e0e5ec; }
QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox { background: white; border: 1px solid #ccd8e5;
    border-radius: 4px; padding: 5px; min-height: 20px; selection-background-color: #2168a6; }
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus { border-color: #3079bd; }
QLineEdit:disabled, QComboBox:disabled, QDoubleSpinBox:disabled { color: #8793a1; background: #f2f4f7; }
QTabWidget::pane { border: 1px solid #dbe3ed; background: white; border-radius: 6px; }
QTabBar::tab { background: #e9eef5; color: #51657a; padding: 9px 14px;
    border: 1px solid #dbe3ed; margin-right: 3px; border-top-left-radius: 5px; border-top-right-radius: 5px; }
QTabBar::tab:selected { background: white; color: #18558b; border-bottom-color: white; }
QTabBar::tab:hover { background: #e0ebf8; }
QTreeView, QTableView, QTextBrowser, QPlainTextEdit { background: white; border: 1px solid #dbe3ed;
    border-radius: 5px; alternate-background-color: #f5f8fc; selection-background-color: #dbeafa;
    selection-color: #163c63; }
QTreeView::item { padding: 4px; }
QHeaderView::section { background: #eef3f9; padding: 7px; border: none;
    border-bottom: 1px solid #dbe3ed; font-weight: 600; }
QLabel[role="heading"] { font-size: 16pt; font-weight: 600; color: #163c63; padding: 5px 0; }
QLabel[role="hint"] { color: #52677d; padding: 6px; }
QLabel[role="status"] { background: #edf4fc; border-radius: 5px; padding: 8px; color: #24557f; }
QToolTip { background: #203247; color: white; padding: 6px; border: none; }
QStatusBar { background: #e9eef5; color: #52677d; }
QSplitter::handle { background: #dbe3ed; width: 5px; }
QProgressBar { border: 1px solid #dbe3ed; border-radius: 4px; background: #edf2f8; text-align: center; }
QProgressBar::chunk { background: #3079bd; }
"""
